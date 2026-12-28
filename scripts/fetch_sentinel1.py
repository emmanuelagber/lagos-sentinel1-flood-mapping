"""Read the Sentinel-1 RTC inputs remotely and cache them on the analysis grid.

Source: Microsoft Planetary Computer STAC, collection ``sentinel-1-rtc``
(provider-processed RTC gamma0 derived from Sentinel-1 IW GRD). The COGs are
streamed over HTTPS with odc-stac; no original GRD product is downloaded.

Writes data/intermediate/s1_{pre,post,recession,prealt}_{vv,vh}.tif (gamma0,
linear power, NaN = no data; GeoTIFF tags ``date`` and ``items``),
data/intermediate/dry_median_vv.tif (VV median of the dry-season items) and
data/intermediate/s1_download_log.json. Existing files are kept (cache).
Note: the dry-season item list in the log is re-queried on each run; it is
checked against the cached median by scripts/verify_provenance.py.
"""
import json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
import rasterio
from src import config as C, data_acquisition as D, raster_io as R

gb = D.get_geobox()
logp = C.DATA_INT / "s1_download_log.json"
log = json.loads(logp.read_text()) if logp.exists() else {}

def save_log():
    logp.write_text(json.dumps(log, indent=2))

for tag, date in [("pre", C.PRE_DATE), ("post", C.POST_DATE), ("recession", C.RECESSION_DATE),
                  ("prealt", C.PRE_ALT_DATE)]:
    paths = [C.DATA_INT / f"s1_{tag}_{b}.tif" for b in ("vv", "vh")]
    if all(p.exists() for p in paths):
        with rasterio.open(paths[0]) as s:
            tags = s.tags(); a = s.read(1)
        log[tag] = {"date": tags.get("date"), "items": tags.get("items", "").split(";"),
                    "valid_fraction": float(np.isfinite(a).mean())}
        print("cached", tag, log[tag], flush=True); continue
    ds = D.load_sentinel1_date(date)
    for b, p in zip(("vv", "vh"), paths):
        R.write(ds[b].values.astype("float32"), p, gb, units="gamma0 linear power", date=date,
                items=";".join(ds.attrs["items"]))
    log[tag] = {"date": date, "items": ds.attrs["items"],
                "valid_fraction": float(np.isfinite(ds["vv"].values).mean())}
    print(tag, log[tag], flush=True); save_log(); del ds

if not (C.DATA_INT / "dry_median_vv.tif").exists():
    D.load_sentinel1_composite(C.DRY_BASELINE_WINDOW, C.DATA_INT, bands=("vv",))
items = [it for it in D.search_sentinel1(C.DRY_BASELINE_WINDOW) if it.properties.get("sat:relative_orbit") == C.S1_RELATIVE_ORBIT]
ids = sorted({it.id for it in items})
log["dry_baseline"] = {"window": C.DRY_BASELINE_WINDOW, "band": "vv", "statistic": "median", "items": ids, "n": len(ids)}
print("dry baseline (VV median) from", len(ids), "scenes", flush=True)
save_log()
