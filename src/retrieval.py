"""Robust retrieval helpers: bounded retries, fresh URL resolution, resumable
and verified downloads, atomic outputs and redaction of signed URLs.

Nothing here touches the science: these functions only decide *how* the
provider-processed RTC COGs are obtained, never *which* data or how they are
processed. They need no network access to be tested (see tests/test_retrieval.py).
"""
from __future__ import annotations

import hashlib
import os
import random
import re
import time
from contextlib import contextmanager
from pathlib import Path
from typing import Callable, Iterable

import requests

# GDAL's own bounded HTTP retries (transient 5xx / 429 / connection resets).
# Set only if the user has not chosen values.
for _k, _v in {"GDAL_HTTP_MAX_RETRY": "5", "GDAL_HTTP_RETRY_DELAY": "2",
               "GDAL_HTTP_TIMEOUT": "120", "GDAL_HTTP_CONNECTTIMEOUT": "30"}.items():
    os.environ.setdefault(_k, _v)


class AcquisitionError(RuntimeError):
    """Raised when data could not be retrieved or verified. Never swallowed."""


# --------------------------------------------------------------------------
# Redaction: signed Planetary Computer URLs carry a SAS token in the query
# --------------------------------------------------------------------------
_QUERY = re.compile(r"(https?://[^\s'\"<>?]+)\?[^\s'\"<>]*")
_SAS = re.compile(r"\b(sig|se|sp|sv|sr|st|skoid|sktid|skt|ske|sks|skv)=[^&\s'\"<>]+")


def redact_url(url: str) -> str:
    """``https://host/path?sv=..&sig=..`` -> ``https://host/path?<redacted>``."""
    return _QUERY.sub(r"\1?<redacted>", str(url))


def redact_text(text: object) -> str:
    """Remove SAS query strings (and stray SAS key=value pairs) from any message."""
    return _SAS.sub(r"\1=<redacted>", redact_url(str(text)))


def install_log_redaction() -> None:
    """Strip SAS tokens from *every* log record in the process.

    Third-party libraries (odc-loader: "Failed to load <signed url> ...", GDAL via
    rasterio) log full signed URLs themselves. A record factory sees each record
    before any handler, so no token can reach the console or a log file.
    Safe to call more than once.
    """
    import logging

    old = logging.getLogRecordFactory()
    if getattr(old, "_redacts_sas", False):
        return

    def factory(*a, **k):
        rec = old(*a, **k)
        try:
            msg = rec.getMessage()
        except Exception:
            return rec
        red = redact_text(msg)
        if red != msg:
            rec.msg, rec.args = red, ()
        return rec
    factory._redacts_sas = True
    logging.setLogRecordFactory(factory)


install_log_redaction()


# --------------------------------------------------------------------------
# Bounded retry with exponential backoff
# --------------------------------------------------------------------------
RETRYABLE = (OSError, requests.exceptions.RequestException, TimeoutError)  # RasterioIOError is an OSError


def backoff_delay(attempt: int, base: float = 2.0, cap: float = 60.0, jitter: float = 0.25,
                  rng: random.Random | None = None) -> float:
    """Delay before retry number ``attempt`` (1 = first retry): base*2^(attempt-1), capped."""
    d = min(cap, base * 2 ** (attempt - 1))
    return d * (1 + jitter * (rng or random).random()) if jitter else d


def retry_call(fn: Callable, *, what: str, attempts: int = 5, base: float = 2.0, cap: float = 60.0,
               retry_on: tuple = RETRYABLE, sleep: Callable[[float], None] = time.sleep,
               log: Callable[[str], None] = print, jitter: float = 0.25):
    """Call ``fn(attempt)`` up to ``attempts`` times. Retries only ``retry_on`` errors.

    ``fn`` receives the attempt number (1-based), so it can re-resolve (re-sign)
    its inputs on every attempt. After the last failure an ``AcquisitionError``
    (with a redacted message and the original exception chained) is raised.
    """
    last = None
    for attempt in range(1, attempts + 1):
        try:
            return fn(attempt)
        except AcquisitionError:
            raise                     # already final (e.g. scene not in catalogue)
        except retry_on as e:  # noqa: PERF203
            last = e
            msg = redact_text(f"{type(e).__name__}: {e}").splitlines()[0][:300]
            if attempt == attempts:
                break
            wait = backoff_delay(attempt, base, cap, jitter)
            log(f"[retry] {what}: attempt {attempt}/{attempts} failed ({msg}); retrying in {wait:.1f} s")
            sleep(wait)
    raise AcquisitionError(f"{what}: failed after {attempts} attempts "
                           f"({type(last).__name__}: {redact_text(last)[:300]})") from None


# --------------------------------------------------------------------------
# Atomic outputs
# --------------------------------------------------------------------------
def part_path(path: Path) -> Path:
    return path.with_name(path.name + ".part")


@contextmanager
def atomic_output(path: Path):
    """Yield a temporary ``<path>.part``; promote it to ``path`` only if the block
    finishes without error. On any failure the partial file is deleted, so an
    interrupted run can never leave something that looks like a valid output."""
    path = Path(path)
    tmp = part_path(path)
    tmp.unlink(missing_ok=True)
    try:
        yield tmp
        if not tmp.exists() or tmp.stat().st_size == 0:
            raise AcquisitionError(f"{path.name}: no output was produced")
        os.replace(tmp, path)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


def remove_stale_parts(folder: Path) -> list[Path]:
    """Delete leftover ``*.part`` files from an interrupted earlier run."""
    gone = []
    for p in Path(folder).glob("*.part"):
        p.unlink(missing_ok=True)
        gone.append(p)
    return gone


def sha256_file(path: Path, chunk: int = 1 << 22) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


# --------------------------------------------------------------------------
# Resumable, verified download of one file
# --------------------------------------------------------------------------
class _Retryable(OSError):
    """HTTP status / truncation that is worth another attempt."""


def _download_once(url: str, part: Path, timeout, chunk: int) -> int:
    """One attempt; appends to ``part`` (Range resume). Returns the expected total size."""
    have = part.stat().st_size if part.exists() else 0
    headers = {"Range": f"bytes={have}-"} if have else {}
    with requests.get(url, stream=True, timeout=timeout, headers=headers) as r:
        if r.status_code == 416:                      # nothing left to fetch / bad range
            part.unlink(missing_ok=True)
            raise _Retryable("HTTP 416 (restarting file)")
        if r.status_code in (401, 403, 408, 429) or r.status_code >= 500:
            raise _Retryable(f"HTTP {r.status_code}")
        r.raise_for_status()
        if r.status_code == 206:
            m = re.match(r"bytes (\d+)-\d+/(\d+)", r.headers.get("Content-Range", ""))
            total = int(m.group(2)) if m else have + int(r.headers.get("Content-Length", 0))
            mode = "ab"
        else:                                         # server ignored Range: start over
            total = int(r.headers.get("Content-Length", 0))
            mode, have = "wb", 0
        with open(part, mode) as fh:
            for block in r.iter_content(chunk):
                fh.write(block)
    size = part.stat().st_size
    if total and size != total:
        raise _Retryable(f"incomplete download ({size} of {total} bytes)")
    return size


def download_verified(resolve_url: Callable[[int], str], dest: Path, *, what: str,
                      attempts: int = 5, base: float = 2.0, cap: float = 60.0,
                      timeout=(30, 120), chunk: int = 1 << 20,
                      validate: Callable[[Path], None] | None = None,
                      sleep: Callable[[float], None] = time.sleep,
                      log: Callable[[str], None] = print) -> dict:
    """Download to ``dest`` via ``dest.part`` with resume, a size check, optional
    ``validate(part)`` (raise on a corrupt file) and an atomic final rename.

    ``resolve_url(attempt)`` is called afresh on every attempt, so expired signed
    URLs are replaced by newly signed ones. Returns {bytes, sha256, attempts_used}.
    An existing, previously validated ``dest`` is reused (cache).
    """
    dest = Path(dest)
    used = {"n": 0}

    def attempt(n: int):
        used["n"] = n
        part = part_path(dest)
        url = resolve_url(n)                 # fresh signature each time
        _download_once(url, part, timeout, chunk)
        if validate is not None:
            try:
                validate(part)
            except Exception as e:           # corrupt content: restart from zero
                part.unlink(missing_ok=True)
                raise _Retryable(f"validation failed: {e}") from None

    if dest.exists() and dest.stat().st_size > 0:
        if validate is not None:
            try:
                validate(dest)
                return {"bytes": dest.stat().st_size, "sha256": sha256_file(dest),
                        "attempts_used": 0, "cached": True}
            except Exception:
                log(f"[cache] {what}: cached file failed validation; re-downloading")
                dest.unlink()
        else:
            return {"bytes": dest.stat().st_size, "sha256": sha256_file(dest),
                    "attempts_used": 0, "cached": True}
    try:
        retry_call(attempt, what=what, attempts=attempts, base=base, cap=cap, sleep=sleep, log=log)
    except BaseException:
        part_path(dest).unlink(missing_ok=True)
        raise
    os.replace(part_path(dest), dest)
    return {"bytes": dest.stat().st_size, "sha256": sha256_file(dest),
            "attempts_used": used["n"], "cached": False}


# --------------------------------------------------------------------------
# Deterministic scene selection and accounting
# --------------------------------------------------------------------------
def select_unique_items(items: Iterable, relative_orbit: int):
    """One item per acquisition on ``relative_orbit`` (the catalogue may list an
    acquisition twice), ordered by (datetime, id) so the result is deterministic."""
    on_track = [it for it in items if it.properties.get("sat:relative_orbit") == relative_orbit]
    seen, out = set(), []
    for it in sorted(on_track, key=lambda i: (i.properties["datetime"], i.id)):
        key = it.properties["datetime"][:16]
        if key not in seen:
            seen.add(key)
            out.append(it)
    return out


def check_expected_scenes(found_ids: Iterable[str], expected_ids: Iterable[str]) -> None:
    """Raise unless the catalogue returned exactly the intended scenes."""
    found, expected = set(found_ids), set(expected_ids)
    missing, extra = sorted(expected - found), sorted(found - expected)
    if missing or extra:
        raise AcquisitionError(
            f"scene list differs from the intended list: missing={missing or 'none'}, "
            f"unexpected={extra or 'none'} (n_found={len(found)}, n_expected={len(expected)})")


def acquire_all(ids: Iterable[str], fetch_one: Callable[[str], dict]) -> dict[str, dict]:
    """Run ``fetch_one(id)`` for **every** id, even after a failure, then raise one
    ``AcquisitionError`` naming all failed scenes. A scene is never skipped silently."""
    ok, failed = {}, {}
    for i in ids:
        try:
            ok[i] = fetch_one(i)
        except AcquisitionError as e:
            failed[i] = str(e)
    if failed:
        lines = "; ".join(f"{k}: {v}" for k, v in failed.items())
        raise AcquisitionError(f"{len(failed)} of {len(ok) + len(failed)} scenes could not be "
                               f"acquired - no composite was written. {lines}")
    return ok
