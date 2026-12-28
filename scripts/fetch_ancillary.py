"""Download ancillary layers onto the analysis grid (cached)."""
import json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
from src import config as C, data_acquisition as D, raster_io as R

gb = D.get_geobox()
meta = {}

def grab(name, collection, asset, resampling, dtype, **kw):
    out = C.DATA_INT / f"{name}.tif"
    if out.exists():
        print("cached", name); return
    da = D.load_single_asset_collection(collection, asset, resampling=resampling, **kw)
    arr = da.values.astype(dtype)
    R.write(arr, out, gb, nodata=(np.nan if dtype == "float32" else 255))
    meta[name] = {"collection": collection, "asset": asset, "items": da.attrs["items"], "resampling": resampling}
    print(name, arr.shape, np.nanmin(arr), np.nanmax(arr))

grab("dem_copernicus_glo30", "cop-dem-glo-30", "data", "bilinear", "float32")
grab("jrc_gsw_occurrence", "jrc-gsw", "occurrence", "nearest", "uint8")
grab("jrc_gsw_seasonality", "jrc-gsw", "seasonality", "nearest", "uint8")
grab("esa_worldcover_2021", "esa-worldcover", "map", "nearest", "uint8",
     query={"esa_worldcover:product_version": {"eq": "2.0.0"}})

state = D.get_lagos_state()
wp = D.get_worldpop("2025")
D.clip_raster_to_bbox(wp, C.DATA_RAW / "worldpop_2025_lagos_100m.tif")
meta["worldpop"] = {"url": D.WORLDPOP_URLS["2025"]}
print("worldpop ok")
b = D.get_ms_buildings(state); print("buildings", len(b))
r = D.get_osm_roads(state); print("roads", len(r))
p = C.DATA_INT / "ancillary_log.json"
old = json.loads(p.read_text()) if p.exists() else {}
old.update(meta); p.write_text(json.dumps(old, indent=2))
