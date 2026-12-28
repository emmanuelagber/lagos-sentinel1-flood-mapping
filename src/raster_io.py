"""GeoTIFF read/write helpers bound to the fixed analysis grid."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import rasterio
from rasterio.features import rasterize

from . import config as C


def grid_profile(geobox, dtype="float32", nodata=np.nan, count=1):
    return {"driver": "GTiff", "height": geobox.shape.y, "width": geobox.shape.x, "count": count,
            "dtype": dtype, "crs": C.CRS_PROC, "transform": geobox.affine, "nodata": nodata,
            "compress": "deflate", "tiled": True, "blockxsize": 512, "blockysize": 512,
            "BIGTIFF": "IF_SAFER"}


def write(arr: np.ndarray, path: Path, geobox, nodata=None, **tags) -> Path:
    arr = np.asarray(arr)
    if arr.dtype == bool:
        arr = arr.astype("uint8")
        nodata = 255 if nodata is None else nodata
    if nodata is None:
        nodata = np.nan if np.issubdtype(arr.dtype, np.floating) else None
    prof = grid_profile(geobox, dtype=arr.dtype.name, nodata=nodata)
    if arr.dtype == np.uint8:
        prof["predictor"] = 1
    from .retrieval import atomic_output
    path = Path(path)
    with atomic_output(path) as tmp:   # never leave a half-written raster at ``path``
        with rasterio.open(tmp, "w", **prof) as dst:
            dst.write(arr, 1)
            if tags:
                dst.update_tags(**{k: str(v) for k, v in tags.items()})
    return path


def read(path: Path, dtype=None) -> np.ndarray:
    with rasterio.open(path) as src:
        a = src.read(1)
        if src.nodata is not None and np.issubdtype(a.dtype, np.floating) and np.isfinite(src.nodata):
            a = np.where(a == src.nodata, np.nan, a)
    return a.astype(dtype) if dtype else a


def read_bool(path: Path) -> np.ndarray:
    return read(path) == 1


def rasterize_polygons(gdf, geobox, values=None, fill=0, dtype="uint8", all_touched=False):
    """Burn polygons (any CRS) onto the analysis grid."""
    g = gdf.to_crs(C.CRS_PROC)
    vals = values if values is not None else [1] * len(g)
    return rasterize(list(zip(g.geometry, vals)), out_shape=(geobox.shape.y, geobox.shape.x),
                     transform=geobox.affine, fill=fill, dtype=dtype, all_touched=all_touched)
