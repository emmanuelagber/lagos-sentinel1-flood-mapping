"""Tests for retry, download, redaction, atomic output and scene accounting.

No internet needed: HTTP behaviour is simulated by a local server on 127.0.0.1.
These test the *software's failure handling*, not the flood analysis.
"""
import sys
import threading
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src import retrieval as RT  # noqa: E402
from src.retrieval import AcquisitionError  # noqa: E402

SAS = "https://acct.blob.core.windows.net/c/x.tif?sv=2021&se=2026-01-01T00%3A00%3A00Z&sr=c&sp=rl&sig=SECRETSECRET%3D"


# ------------------------------------------------------------------ redaction
def test_redact_url_and_text_hide_tokens():
    assert "SECRET" not in RT.redact_url(SAS) and RT.redact_url(SAS).endswith("?<redacted>")
    msg = f"RasterioIOError: '/vsicurl/{SAS}' not recognized; sig=SECRETSECRET"
    out = RT.redact_text(msg)
    assert "SECRET" not in out and "x.tif" in out


def test_error_messages_never_contain_token():
    def boom(n):
        raise OSError(f"Read failed for {SAS}")
    with pytest.raises(AcquisitionError) as ei:
        RT.retry_call(boom, what="scene A", attempts=2, sleep=lambda s: None, log=lambda m: None)
    assert "SECRET" not in str(ei.value) and "SECRET" not in repr(ei.value.__cause__)


# ----------------------------------------------------------------------- retry
def test_retry_succeeds_after_transient_failures_with_growing_backoff():
    calls, waits, logs = [], [], []

    def flaky(n):
        calls.append(n)
        if n < 3:
            raise OSError("_TIFFPartialReadStripArray: Cannot read offset/size for strile")
        return "ok"
    assert RT.retry_call(flaky, what="x", attempts=5, base=2, jitter=0, sleep=waits.append,
                         log=logs.append) == "ok"
    assert calls == [1, 2, 3] and waits == [2, 4] and len(logs) == 2


def test_backoff_is_capped():
    assert RT.backoff_delay(10, base=2, cap=60, jitter=0) == 60


def test_retry_is_bounded_and_raises_acquisition_error():
    calls = []

    def always(n):
        calls.append(n)
        raise OSError("Read failed")
    with pytest.raises(AcquisitionError, match="failed after 3 attempts"):
        RT.retry_call(always, what="scene", attempts=3, sleep=lambda s: None, log=lambda m: None)
    assert calls == [1, 2, 3]


def test_non_retryable_errors_are_not_retried():
    calls = []

    def bad(n):
        calls.append(n)
        raise ValueError("programming error")
    with pytest.raises(ValueError):
        RT.retry_call(bad, what="x", attempts=5, sleep=lambda s: None)
    assert calls == [1]


def test_acquisition_error_is_final_even_with_broad_retry_on():
    calls = []

    def missing(n):
        calls.append(n)
        raise AcquisitionError("item not in catalogue")
    with pytest.raises(AcquisitionError):
        RT.retry_call(missing, what="x", attempts=5, retry_on=(Exception,), sleep=lambda s: None)
    assert calls == [1]


# ------------------------------------------------------------ atomic outputs
def test_atomic_output_promotes_on_success(tmp_path):
    out = tmp_path / "a.tif"
    with RT.atomic_output(out) as tmp:
        tmp.write_bytes(b"data")
        assert not out.exists()
    assert out.read_bytes() == b"data" and not RT.part_path(out).exists()


def test_atomic_output_leaves_nothing_on_failure(tmp_path):
    out = tmp_path / "a.tif"
    with pytest.raises(RuntimeError):
        with RT.atomic_output(out) as tmp:
            tmp.write_bytes(b"half")
            raise RuntimeError("crash mid-write")
    assert not out.exists() and not RT.part_path(out).exists()


def test_atomic_output_does_not_replace_good_file_on_failure(tmp_path):
    out = tmp_path / "a.tif"
    out.write_bytes(b"good")
    with pytest.raises(RuntimeError):
        with RT.atomic_output(out) as tmp:
            tmp.write_bytes(b"bad")
            raise RuntimeError
    assert out.read_bytes() == b"good"


def test_empty_output_is_rejected(tmp_path):
    with pytest.raises(AcquisitionError):
        with RT.atomic_output(tmp_path / "e.tif") as tmp:
            tmp.write_bytes(b"")
    assert not (tmp_path / "e.tif").exists()


def test_remove_stale_parts(tmp_path):
    (tmp_path / "x.tif.part").write_bytes(b"1")
    (tmp_path / "y.tif").write_bytes(b"1")
    assert [p.name for p in RT.remove_stale_parts(tmp_path)] == ["x.tif.part"]
    assert (tmp_path / "y.tif").exists()


def test_raster_write_is_atomic(tmp_path, monkeypatch):
    from src import raster_io as R
    gb = SimpleNamespace(shape=SimpleNamespace(y=4, x=4), affine=__import__("affine").Affine(10, 0, 0, 0, -10, 40))
    out = tmp_path / "r.tif"
    R.write(np.ones((4, 4), "float32"), out, gb)
    assert out.exists() and not RT.part_path(out).exists()
    out2 = tmp_path / "bad.tif"
    with pytest.raises(Exception):
        R.write(np.ones((2, 4, 4), "float32"), out2, gb)   # wrong dimensionality -> rasterio error
    assert not out2.exists() and not RT.part_path(out2).exists()


# ------------------------------------------------------------------ downloads
PAYLOAD = bytes(range(256)) * 400  # 102 400 bytes


class _Server:
    """Local HTTP server. ``plan`` is a list of behaviours per request:
    'ok', '500', '403', 'truncate' (sends half, then closes)."""

    def __init__(self, plan):
        self.plan, self.requests = list(plan), []
        outer = self

        class H(BaseHTTPRequestHandler):
            def log_message(self, *a):
                pass

            def do_GET(self):
                mode = outer.plan.pop(0) if outer.plan else "ok"
                rng = self.headers.get("Range")
                outer.requests.append((mode, rng))
                if mode in ("500", "403"):
                    self.send_response(int(mode)); self.send_header("Content-Length", "0"); self.end_headers(); return
                start = int(rng.split("=")[1].split("-")[0]) if rng else 0
                body = PAYLOAD[start:]
                self.send_response(206 if rng else 200)
                if rng:
                    self.send_header("Content-Range", f"bytes {start}-{len(PAYLOAD) - 1}/{len(PAYLOAD)}")
                self.send_header("Content-Length", str(len(body)))
                self.end_headers()
                if mode == "truncate":
                    self.wfile.write(body[: len(body) // 2]); self.wfile.flush(); self.close_connection = True; return
                self.wfile.write(body)
        self.srv = HTTPServer(("127.0.0.1", 0), H)
        self.url = f"http://127.0.0.1:{self.srv.server_port}/f.bin"
        threading.Thread(target=self.srv.serve_forever, daemon=True).start()

    def close(self):
        self.srv.shutdown(); self.srv.server_close()


@pytest.fixture
def server():
    made = []

    def make(plan):
        s = _Server(plan); made.append(s); return s
    yield make
    for s in made:
        s.close()


def _dl(url_fn, dest, **kw):
    return RT.download_verified(url_fn, dest, what="t", sleep=lambda s: None, log=lambda m: None, **kw)


def test_download_retries_http_errors_and_resolves_url_each_attempt(server, tmp_path):
    s = server(["500", "403", "ok"])
    resolved = []

    def url(n):
        resolved.append(n)          # stands in for a fresh STAC lookup + signature
        return s.url
    info = _dl(url, tmp_path / "f.bin")
    assert (tmp_path / "f.bin").read_bytes() == PAYLOAD
    assert resolved == [1, 2, 3] and info["attempts_used"] == 3
    assert info["bytes"] == len(PAYLOAD) and len(info["sha256"]) == 64
    assert not RT.part_path(tmp_path / "f.bin").exists()


def test_download_resumes_after_truncation(server, tmp_path):
    s = server(["truncate", "ok"])
    _dl(lambda n: s.url, tmp_path / "f.bin", chunk=4096)
    assert (tmp_path / "f.bin").read_bytes() == PAYLOAD
    assert s.requests[1][1] is not None and s.requests[1][1].startswith("bytes=")  # Range resume


def test_failed_download_leaves_no_file(server, tmp_path):
    s = server(["500"] * 10)
    with pytest.raises(AcquisitionError):
        _dl(lambda n: s.url, tmp_path / "f.bin", attempts=3)
    assert list(tmp_path.iterdir()) == []


def test_corrupt_download_is_not_accepted(server, tmp_path):
    s = server(["ok"] * 10)

    def validate(p):
        raise ValueError("not a TIFF")
    with pytest.raises(AcquisitionError):
        _dl(lambda n: s.url, tmp_path / "f.bin", attempts=2, validate=validate)
    assert list(tmp_path.iterdir()) == []


def test_cached_file_is_reused_only_if_valid(server, tmp_path):
    s = server([])
    dest = tmp_path / "f.bin"
    dest.write_bytes(PAYLOAD)
    info = _dl(lambda n: s.url, dest, validate=lambda p: None)
    assert info["cached"] and s.requests == []
    dest.write_bytes(b"corrupt")                      # now invalid -> refetched

    def validate(p):
        if p.read_bytes() != PAYLOAD:
            raise ValueError("bad")
    info = _dl(lambda n: s.url, dest, validate=validate)
    assert not info["cached"] and dest.read_bytes() == PAYLOAD


def test_download_url_never_logged(server, tmp_path):
    s = server(["500", "ok"])
    logs = []
    RT.download_verified(lambda n: s.url + "?sig=SECRETTOKEN", tmp_path / "f.bin", what="t",
                         sleep=lambda x: None, log=logs.append)
    assert logs and all("SECRETTOKEN" not in m for m in logs)


# ------------------------------------------------- scene selection/accounting
def _item(i, dt, orbit=95):
    return SimpleNamespace(id=i, properties={"datetime": dt, "sat:relative_orbit": orbit})


def test_select_unique_items_is_deterministic_and_dedupes():
    a = _item("b_rtc", "2026-01-06T05:30:03Z")
    b = _item("a_rtc", "2025-12-01T05:30:06Z")
    dup = _item("c_rtc", "2025-12-01T05:30:06Z")
    other = _item("z_rtc", "2025-12-02T05:30:06Z", orbit=7)
    r1 = RT.select_unique_items([a, dup, b, other], 95)
    r2 = RT.select_unique_items([other, b, a, dup], 95)
    assert [i.id for i in r1] == [i.id for i in r2] == ["a_rtc", "b_rtc"]


def test_missing_or_extra_scene_is_reported():
    RT.check_expected_scenes(["a", "b"], ["b", "a"])
    with pytest.raises(AcquisitionError, match="missing=\\['c'\\]"):
        RT.check_expected_scenes(["a", "b"], ["a", "b", "c"])
    with pytest.raises(AcquisitionError, match="unexpected=\\['x'\\]"):
        RT.check_expected_scenes(["a", "x"], ["a"])


def test_acquire_all_tries_every_scene_then_fails_loudly():
    tried = []

    def fetch(i):
        tried.append(i)
        if i == "s3":
            raise AcquisitionError("Read failed")
        return {"id": i}
    with pytest.raises(AcquisitionError) as ei:
        RT.acquire_all([f"s{k}" for k in range(1, 9)], fetch)
    assert tried == [f"s{k}" for k in range(1, 9)]          # nothing skipped
    assert "1 of 8" in str(ei.value) and "s3" in str(ei.value) and "no composite was written" in str(ei.value)


def test_acquire_all_returns_every_scene_on_success():
    assert set(RT.acquire_all(["a", "b"], lambda i: {"id": i})) == {"a", "b"}


def test_configured_dry_baseline_list_is_complete_and_unique():
    from src import config as C
    assert len(C.DRY_BASELINE_ITEMS) == 8 == len(set(C.DRY_BASELINE_ITEMS))
    assert list(C.DRY_BASELINE_ITEMS) == sorted(C.DRY_BASELINE_ITEMS, key=lambda s: s.split("_")[4])


# ------------------------------------------ composite: crops, median, failures
import affine  # noqa: E402
import rasterio  # noqa: E402

from src import data_acquisition as D  # noqa: E402


def _gb(h=8, w=8):
    from collections import namedtuple
    return SimpleNamespace(shape=namedtuple("Shape2d", "y x")(h, w), affine=affine.Affine(10, 0, 466490, 0, -10, 740850))


def _fake_item(item_id, dt="2025-12-01T05:30:06Z"):
    it = SimpleNamespace(id=item_id, properties={"datetime": dt, "sat:relative_orbit": 95})
    it.clone = lambda: it
    it.assets = {"vv": SimpleNamespace(href="https://h/x.tif?sig=SECRETTOKEN")}
    return it


def _patch_load(monkeypatch, values, fail_first=None):
    """Stub the remote read: returns a constant-valued array per item id."""
    import xarray as xr
    calls = {"n": 0}

    def fake_load(items, bands, **kw):
        calls["n"] += 1
        if fail_first and calls["n"] <= fail_first:
            raise OSError("_TIFFPartialReadStripArray: Cannot read offset/size for strile "
                          "/vsicurl/https://h/x.tif?sig=SECRETTOKEN")
        v = values[items[0].id]
        return xr.Dataset({bands[0]: (("time", "y", "x"), np.full((1, 8, 8), v, "float32"))})
    monkeypatch.setattr(D, "load_stac_raster", fake_load)
    monkeypatch.setattr(D, "resolve_item", lambda i, *a, **k: _fake_item(i))
    return calls


def test_fetch_scene_crop_retries_with_fresh_item_and_caches(monkeypatch, tmp_path):
    calls = _patch_load(monkeypatch, {"s1": 0.5}, fail_first=2)
    logs, waits = [], []
    info = D.fetch_scene_crop("s1", "vv", _gb(), tmp_path, sleep=waits.append, log=logs.append)
    assert info["attempts_used"] == 3 and not info["cached"] and len(waits) == 2
    assert all("SECRET" not in m for m in logs) and "SECRET" not in info["href"]
    with rasterio.open(tmp_path / "s1_vv.tif") as s:
        assert np.allclose(s.read(1), 0.5) and s.tags()["item"] == "s1"
    assert not list(tmp_path.glob("*.part"))
    before = calls["n"]
    again = D.fetch_scene_crop("s1", "vv", _gb(), tmp_path)           # valid cache reused
    assert again["cached"] and calls["n"] == before


def test_fetch_scene_crop_gives_up_and_leaves_nothing(monkeypatch, tmp_path):
    _patch_load(monkeypatch, {"s1": 0.5}, fail_first=99)
    with pytest.raises(AcquisitionError) as ei:
        D.fetch_scene_crop("s1", "vv", _gb(), tmp_path, attempts=3, sleep=lambda s: None, log=lambda m: None)
    assert "SECRET" not in str(ei.value)
    assert list(tmp_path.iterdir()) == []


def test_corrupt_cached_crop_is_replaced(monkeypatch, tmp_path):
    _patch_load(monkeypatch, {"s1": 0.5})
    (tmp_path / "s1_vv.tif").write_bytes(b"not a tiff")
    info = D.fetch_scene_crop("s1", "vv", _gb(), tmp_path, log=lambda m: None)
    assert not info["cached"]
    with rasterio.open(tmp_path / "s1_vv.tif") as s:
        assert np.allclose(s.read(1), 0.5)


def test_median_of_crops_is_order_independent_and_nan_aware(tmp_path):
    from src import raster_io as R
    gb = _gb()
    arrs = [np.full((8, 8), v, "float32") for v in (1.0, 2.0, 3.0, 10.0)]
    arrs[0][0, 0] = np.nan                                            # one missing observation
    paths = []
    for k, a in enumerate(arrs):
        R.write(a, tmp_path / f"c{k}.tif", gb)
        paths.append(tmp_path / f"c{k}.tif")
    D.median_of_crops(paths, tmp_path / "m1.tif", gb, {"items": "a;b"})
    D.median_of_crops(paths[::-1], tmp_path / "m2.tif", gb, {"items": "a;b"})
    m1, m2 = (rasterio.open(tmp_path / n).read(1) for n in ("m1.tif", "m2.tif"))
    assert np.array_equal(m1, m2, equal_nan=True)
    assert m1[1, 1] == 2.5 and m1[0, 0] == 3.0                        # median of 4 / of 3 valid


def test_composite_fails_loudly_without_writing_when_a_scene_fails(monkeypatch, tmp_path):
    ids = [f"S1A_{k}_rtc" for k in range(1, 4)]
    items = [_fake_item(i, f"2025-12-0{k}T05:30:06Z") for k, i in enumerate(ids, 1)]
    monkeypatch.setattr(D, "search_sentinel1", lambda *a, **k: items)
    monkeypatch.setattr(D, "get_geobox", lambda *a, **k: _gb())
    monkeypatch.setattr(RT.time, "sleep", lambda s: None)
    _patch_load(monkeypatch, {i: 0.1 for i in ids})
    real = D.fetch_scene_crop

    def flaky(item_id, band, gb, folder=None, **kw):
        if item_id == ids[1]:
            raise AcquisitionError("Read failed")
        return real(item_id, band, gb, folder, **kw)
    monkeypatch.setattr(D, "fetch_scene_crop", flaky)
    out = tmp_path / "out"
    out.mkdir()
    with pytest.raises(AcquisitionError, match=r"1 of 3 scenes.*no composite was written"):
        D.load_sentinel1_composite("w", out, expected_ids=ids, crop_folder=tmp_path / "crops")
    assert list(out.iterdir()) == []                                   # no raster, no partial file
    assert (tmp_path / "crops" / f"{ids[0]}_vv.tif").exists()          # other scenes stay cached
    assert (tmp_path / "crops" / f"{ids[2]}_vv.tif").exists()          # ... and were still attempted


def test_composite_success_records_all_scene_ids(monkeypatch, tmp_path):
    import json
    ids = [f"S1A_{k}_rtc" for k in range(1, 4)]
    items = [_fake_item(i, f"2025-12-0{k}T05:30:06Z") for k, i in enumerate(ids, 1)]
    monkeypatch.setattr(D, "search_sentinel1", lambda *a, **k: items[::-1])   # unordered on purpose
    monkeypatch.setattr(D, "get_geobox", lambda *a, **k: _gb())
    _patch_load(monkeypatch, {ids[0]: 1.0, ids[1]: 2.0, ids[2]: 6.0})
    out = tmp_path / "out"
    out.mkdir()
    got = D.load_sentinel1_composite("w", out, expected_ids=ids, crop_folder=tmp_path / "crops")
    assert got == ids
    with rasterio.open(out / "dry_median_vv.tif") as s:
        assert s.tags()["items"] == ";".join(ids) and np.allclose(s.read(1), 2.0)
    prov = json.loads((out / "dry_median_vv.provenance.json").read_text())
    assert [x["item_id"] for x in prov["scenes"]] == ids
    assert "SECRET" not in json.dumps(prov) and all(len(x["sha256"]) == 64 for x in prov["scenes"])
    assert not list(out.glob("*.part"))


def test_composite_stops_if_catalogue_list_differs(monkeypatch, tmp_path):
    ids = ["a_rtc", "b_rtc"]
    items = [_fake_item("a_rtc", "2025-12-01T05:30:06Z")]
    monkeypatch.setattr(D, "search_sentinel1", lambda *a, **k: items)
    monkeypatch.setattr(RT.time, "sleep", lambda s: None)
    with pytest.raises(AcquisitionError, match="missing=\\['b_rtc'\\]"):
        D.load_sentinel1_composite("w", tmp_path, expected_ids=ids, crop_folder=tmp_path / "c")
    assert not list(tmp_path.glob("*.tif"))


def test_third_party_log_records_are_redacted(caplog, capfd):
    import logging
    RT.install_log_redaction()
    RT.install_log_redaction()                       # idempotent
    log = logging.getLogger("odc.loader.test")
    with caplog.at_level(logging.WARNING):
        log.warning("Failed to load %s:%d due to rasterio error: '%s'", SAS, 1, "Read failed")
    assert "SECRET" not in caplog.text and "<redacted>" in caplog.text
    assert "Failed to load" in caplog.text and "x.tif" in caplog.text


def test_ancillary_download_retries_timeouts_and_validates_gzip(server, tmp_path):
    import gzip as gz
    s = server(["truncate", "500", "ok"])
    # payload is not gzip: validation must reject it rather than accept a bad file
    def check(p):
        with gz.open(p, "rb") as fh:
            fh.read()
    with pytest.raises(AcquisitionError):
        _dl(lambda n: s.url, tmp_path / "t.gz", attempts=3, validate=check)
    assert list(tmp_path.iterdir()) == []
