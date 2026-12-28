"""Sentinel-1 preprocessing applied on top of the RTC product.

What the input product (Planetary Computer ``sentinel-1-rtc``) has *already*
had applied by its producer: GRD border-noise removal, thermal-noise removal,
radiometric calibration, radiometric terrain flattening to gamma0 (using the
Copernicus GLO-30 DEM) and orthorectification to a 10 m UTM grid.

What this module adds:

* validity masking (non-positive / NaN power, swath edges),
* linear <-> dB conversion,
* Lee adaptive speckle filtering in the linear power domain,
* clipping to the study-area polygon,
* derived quantities: VV-VH ratio and pre/post change.

None of the producer-side corrections are repeated here.
"""
from __future__ import annotations

import numpy as np
from scipy import ndimage

EPS = 1e-10


def lin_to_db(x):
    """Linear power -> decibels (10 log10). Non-positive values become NaN.

    Works on numpy arrays (returns float32 if the input is float32) and on
    xarray objects.
    """
    if hasattr(x, "where"):  # xarray
        return 10.0 * np.log10(x.where(x > 0))
    x = np.asarray(x)
    dtype = x.dtype if x.dtype == np.float32 else np.float64
    out = np.full(x.shape, np.nan, dtype=dtype)
    pos = x > 0
    out[pos] = 10.0 * np.log10(x[pos])
    return out


def db_to_lin(x):
    """Decibels -> linear power."""
    return 10.0 ** (x / 10.0) if hasattr(x, "where") else 10.0 ** (np.asarray(x) / 10.0)


def _lee_block(img: np.ndarray, size: int, enl: float | None) -> np.ndarray:
    img = np.asarray(img, dtype="float64")
    valid = np.isfinite(img)
    x = np.where(valid, img, 0.0)
    w = ndimage.uniform_filter(valid.astype("float64"), size)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = ndimage.uniform_filter(x, size) / w
        sq = ndimage.uniform_filter(x * x, size) / w
    var = np.clip(sq - mean * mean, 0, None)
    if enl is not None:
        noise_var = mean * mean / enl           # multiplicative speckle model
    else:
        noise_var = np.full_like(var, np.nanmean(var[valid]))
    with np.errstate(invalid="ignore", divide="ignore"):
        weight = np.clip((var - noise_var) / var, 0, 1)
    weight = np.where(var > 0, weight, 0.0)
    out = mean + weight * (x - mean)
    out[~valid] = np.nan
    return out.astype("float32")


def lee_filter(img: np.ndarray, size: int = 5, enl: float | None = None,
               block_rows: int = 512) -> np.ndarray:
    """Lee (1980) adaptive speckle filter on linear-power imagery.

    ``out = mean + W (img - mean)`` with ``W = 1 - Cu^2 / Ci^2`` (clipped to
    [0, 1]), where ``Ci`` is the local coefficient of variation and
    ``Cu^2 = 1/ENL`` the speckle coefficient of variation.  In homogeneous
    areas W -> 0 (local mean); at edges and point targets W -> 1 (original
    value is kept).  If ``enl`` is None an additive noise variance equal to
    the mean local variance is used instead (only for testing).

    NaNs are handled by normalised convolution so swath edges do not bleed.
    Large images are processed in overlapping row strips to bound memory use.
    """
    img = np.asarray(img)
    if img.shape[0] <= block_rows * 1.5:
        return _lee_block(img, size, enl)
    pad = size
    out = np.empty(img.shape, dtype="float32")
    for r0 in range(0, img.shape[0], block_rows):
        r1 = min(r0 + block_rows, img.shape[0])
        a0, a1 = max(r0 - pad, 0), min(r1 + pad, img.shape[0])
        blk = _lee_block(img[a0:a1], size, enl)
        out[r0:r1] = blk[r0 - a0:r0 - a0 + (r1 - r0)]
    return out


def enl_estimate(img: np.ndarray, mask: np.ndarray) -> float:
    """Equivalent Number of Looks over a homogeneous region: mean^2 / var."""
    v = img[mask & np.isfinite(img)]
    return float(v.mean() ** 2 / v.var())


def mask_to_polygon(da, geom, crs):
    """Clip an xarray DataArray / Dataset to a shapely polygon (keeps grid)."""
    import rioxarray  # noqa: F401  (registers .rio)

    da = da.rio.write_crs(crs) if da.rio.crs is None else da
    return da.rio.clip([geom], crs=crs, drop=False, all_touched=False)


def vv_vh_ratio_db(vv_db, vh_db):
    """Cross-pol ratio in dB (VV/VH in linear = VV_dB - VH_dB)."""
    return vv_db - vh_db


def change_db(pre_db, post_db):
    """Backscatter change post - pre in dB (log-ratio of linear power)."""
    return post_db - pre_db
