"""Check that the cached Sentinel-1 rasters match the remote source.

For each cached single-date raster (data/intermediate/s1_<tag>_<pol>.tif):

1. reads the STAC item id stored in the GeoTIFF ``items`` tag;
2. re-queries that item from the Microsoft Planetary Computer STAC API and
   records its catalogue metadata (platform, time, orbit, mode, product type,
   polarisations, resolution, processing level);
3. re-reads three 512 x 512 windows of the remote COG (anonymous, signed URL)
   and compares them pixel by pixel with the cached file.

For the dry-season VV median (data/intermediate/dry_median_vv.tif, which has
no item tags) it re-queries the same-track items in the baseline window,
recomputes the median for the same three windows from the remote COGs and
compares it with the cached file.

Writes:
  outputs/statistics/sentinel1_provenance.csv
  outputs/statistics/provenance_verification.csv

The check covers the sampled windows only (3 x 262,144 pixels per raster).
It shows that the cached files equal what Planetary Computer serves for the
recorded item ids; it does not compare against ESA / Copernicus Data Space
or ASF copies of the original GRD products.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
import rasterio
from rasterio.windows import Window, from_bounds

from src import config as C, data_acquisition as D

# window offsets (col, row) on the analysis grid, chosen inside the swath
WINDOWS = [(4500, 1200), (9000, 1800), (13500, 2400)]
SIZE = 512
TAGS = ["pre", "post", "recession", "prealt"]
ROLE = {"pre": "pre-event (primary baseline)", "post": "post-event (analysis image)",
        "recession": "recession check", "prealt": "pre-event (alternative baseline)",
        "dry": "dry-season median baseline member"}


def remote_window(href, cached, w):
    from src.retrieval import retry_call
    return retry_call(lambda n: _remote_window(href, cached, w), what="remote window read",
                      retry_on=(Exception,))


def _remote_window(href, cached, w):
    with rasterio.open(href) as r:
        rw = from_bounds(*cached.window_bounds(w), transform=r.transform)
        rw = rw.round_offsets().round_lengths()
        off_ok = abs((cached.transform.c - r.transform.c) / C.RESOLUTION % 1) < 1e-9 and \
            abs((cached.transform.f - r.transform.f) / C.RESOLUTION % 1) < 1e-9
        a = r.read(1, window=rw, boundless=True, fill_value=-32768).astype("float32")
    a[a <= 0] = np.nan  # same rule as data_acquisition.load_sentinel1_date
    return a, off_ok


def compare(a, b):
    both = np.isfinite(a) & np.isfinite(b)
    mismatch_mask = np.isfinite(a) != np.isfinite(b)
    d = np.abs(a[both] - b[both]) if both.any() else np.array([np.nan])
    return dict(valid_pixels_compared=int(both.sum()), nodata_mask_mismatches=int(mismatch_mask.sum()),
                max_abs_diff=float(np.nanmax(d)), identical=bool(both.any() and np.array_equal(a[both], b[both])))


def meta(it):
    p = it.properties
    return {"product_id": it.id, "source": "Microsoft Planetary Computer STAC API",
            "collection": it.collection_id, "platform": p.get("platform"),
            "acquired_utc": p.get("datetime"), "orbit_state": p.get("sat:orbit_state"),
            "relative_orbit": p.get("sat:relative_orbit"), "absolute_orbit": p.get("sat:absolute_orbit"),
            "instrument_mode": p.get("sar:instrument_mode"), "source_product_type": p.get("sar:product_type"),
            "polarizations": "+".join(p.get("sar:polarizations", [])),
            "native_resolution_range_m": p.get("sar:resolution_range"),
            "native_resolution_azimuth_m": p.get("sar:resolution_azimuth"),
            "pixel_spacing_m": p.get("sar:pixel_spacing_range"),
            "enl_metadata": p.get("sar:looks_equivalent_number"), "crs": p.get("proj:code") or p.get("proj:epsg"),
            "processing_level": "RTC gamma0 (provider-processed from GRD), linear power"}


cat = D.stac_client()
coll = cat.get_collection(C.S1_COLLECTION)
prov, ver = [], []

for tag in TAGS:
    for pol in ("vv", "vh"):
        fp = C.DATA_INT / f"s1_{tag}_{pol}.tif"
        with rasterio.open(fp) as s:
            iid = s.tags()["items"]
            it = coll.get_item(iid)
            if pol == "vv":
                prov.append({"role": ROLE[tag], "cached_file": f"data/intermediate/s1_{tag}_{{vv,vh}}.tif", **meta(it)})
            for (c0, r0) in WINDOWS:
                w = Window(c0, r0, SIZE, SIZE)
                cached = s.read(1, window=w)
                remote, off_ok = remote_window(it.assets[pol].href, s, w)
                ver.append({"cached_file": fp.name, "product_id": iid, "window_col_row": f"{c0},{r0}",
                            "grid_offset_integer": off_ok, **compare(cached, remote)})
                print(ver[-1], flush=True)

# dry-season median: same item selection rule as load_sentinel1_composite
from src.retrieval import select_unique_items
uniq = select_unique_items(D.search_sentinel1(C.DRY_BASELINE_WINDOW), C.S1_RELATIVE_ORBIT)
for it in uniq:
    prov.append({"role": ROLE["dry"], "cached_file": "data/intermediate/dry_median_vv.tif (VV median of 8)", **meta(it)})
with rasterio.open(C.DATA_INT / "dry_median_vv.tif") as s:
    for (c0, r0) in WINDOWS:
        w = Window(c0, r0, SIZE, SIZE)
        cached = s.read(1, window=w)
        stack = []
        for it in uniq:
            a, off_ok = remote_window(it.assets["vv"].href, s, w)
            stack.append(a)
        with np.errstate(all="ignore"):
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                med = np.nanmedian(np.stack(stack), axis=0).astype("float32")
        ver.append({"cached_file": "dry_median_vv.tif", "product_id": f"median of {len(uniq)} items",
                    "window_col_row": f"{c0},{r0}", "grid_offset_integer": off_ok, **compare(cached, med)})
        print(ver[-1], flush=True)

pd.DataFrame(prov).to_csv(C.OUT_STATS / "sentinel1_provenance.csv", index=False)
pd.DataFrame(ver).to_csv(C.OUT_STATS / "provenance_verification.csv", index=False)
print("written sentinel1_provenance.csv and provenance_verification.csv")
