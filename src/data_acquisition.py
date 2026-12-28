"""Data acquisition: boundaries, Sentinel-1, DEM, surface water, land cover,
population, buildings and roads.

All sources are public and accessed anonymously:

* Sentinel-1 RTC, Copernicus DEM GLO-30, JRC Global Surface Water and ESA
  WorldCover are read as Cloud-Optimised GeoTIFFs from the Microsoft Planetary
  Computer STAC catalogue (https://planetarycomputer.microsoft.com).
* Administrative boundaries come from geoBoundaries (gbOpen, CC BY 4.0).
* Population comes from WorldPop (CC BY 4.0).
* Building footprints come from Microsoft Global ML Building Footprints (ODbL).
* Roads come from OpenStreetMap via the Overpass API (ODbL).

Every downloader caches its result under ``data/raw`` so repeated runs do not
hit the network again.
"""
from __future__ import annotations

import gzip
import io
import json
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import requests
from shapely.geometry import shape

from . import config as C

# --------------------------------------------------------------------------
# Administrative boundaries
# --------------------------------------------------------------------------

def geoboundaries_meta(level: str) -> dict:
    """Return the geoBoundaries API metadata record for Nigeria at ``level``."""
    r = requests.get(C.GEOBOUNDARIES_API.format(level=level), timeout=60)
    r.raise_for_status()
    return r.json()


def get_boundaries(level: str = "ADM1") -> gpd.GeoDataFrame:
    """Download (once) and return Nigerian geoBoundaries for ``level``."""
    out = C.DATA_RAW / f"geoBoundaries_NGA_{level}.gpkg"
    meta_out = C.DATA_RAW / f"geoBoundaries_NGA_{level}_meta.json"
    if not out.exists():
        meta = geoboundaries_meta(level)
        r = requests.get(meta["gjDownloadURL"], timeout=300)
        r.raise_for_status()
        gdf = gpd.read_file(io.BytesIO(r.content))
        gdf.to_file(out, driver="GPKG")
        meta_out.write_text(json.dumps(meta, indent=2))
    return gpd.read_file(out)


def get_lagos_state() -> gpd.GeoDataFrame:
    """Lagos State polygon (geoBoundaries ADM1) in EPSG:4326."""
    adm1 = get_boundaries("ADM1")
    lagos = adm1[adm1["shapeName"].str.lower().str.contains("lagos")].copy()
    if len(lagos) != 1:
        raise ValueError(f"Expected one Lagos polygon, found {len(lagos)}")
    return lagos.to_crs(C.CRS_GEO).reset_index(drop=True)


def get_lagos_lgas() -> gpd.GeoDataFrame:
    """Local Government Areas (ADM2) whose representative point lies in Lagos State."""
    adm2 = get_boundaries("ADM2").to_crs(C.CRS_GEO)
    state = get_lagos_state().geometry.iloc[0]
    inside = adm2.representative_point().within(state)
    return adm2[inside].reset_index(drop=True)


# --------------------------------------------------------------------------
# STAC helpers (Microsoft Planetary Computer)
# --------------------------------------------------------------------------

def stac_client():
    import planetary_computer
    import pystac_client

    return pystac_client.Client.open(C.STAC_URL, modifier=planetary_computer.sign_inplace)


def search_sentinel1(datetime: str, bbox=C.LAGOS_BBOX, collection: str = C.S1_COLLECTION):
    """Return a list of Sentinel-1 STAC items intersecting ``bbox`` in ``datetime``."""
    cat = stac_client()
    items = cat.search(collections=[collection], bbox=bbox, datetime=datetime).item_collection()
    return list(items)


def sentinel1_metadata_table(items, aoi_geom=None) -> pd.DataFrame:
    """Tabulate acquisition metadata for a list of Sentinel-1 STAC items.

    ``aoi_geom`` (EPSG:4326) if given adds the fraction of the AOI covered by
    each scene footprint.
    """
    rows = []
    for it in items:
        p = it.properties
        geom = shape(it.geometry)
        row = {
            "product_id": it.id.removesuffix("_rtc"),
            "stac_id": it.id,
            "acquired_utc": pd.Timestamp(p["datetime"]).tz_convert(None) if pd.Timestamp(p["datetime"]).tzinfo else pd.Timestamp(p["datetime"]),
            "platform": str(p.get("platform", "")).lower(),
            "orbit_state": p.get("sat:orbit_state"),
            "relative_orbit": p.get("sat:relative_orbit"),
            "absolute_orbit": p.get("sat:absolute_orbit"),
            "instrument_mode": p.get("sar:instrument_mode"),
            "polarizations": ",".join(p.get("sar:polarizations", [])),
            "product_type": p.get("sar:product_type"),
            "resolution_m": p.get("sar:resolution_range"),
        }
        if aoi_geom is not None:
            row["aoi_coverage_frac"] = round(geom.intersection(aoi_geom).area / aoi_geom.area, 3)
        rows.append(row)
    df = pd.DataFrame(rows)
    if len(df):
        # The catalogue occasionally lists the same acquisition twice (product
        # re-processing); keep one row per acquisition.
        df = df.sort_values("acquired_utc").drop_duplicates(subset=["acquired_utc", "relative_orbit"])
    return df.reset_index(drop=True)


def get_geobox(resolution=C.RESOLUTION):
    """The fixed analysis grid: Lagos State envelope in UTM 31N, snapped to
    multiples of the pixel size (identical to the native RTC pixel lattice)."""
    from odc.geo.geobox import GeoBox
    from odc.geo.geom import BoundingBox

    state = get_lagos_state().to_crs(C.CRS_PROC)
    x0, y0, x1, y1 = state.total_bounds
    pad = 200.0
    bb = BoundingBox(x0 - pad, y0 - pad, x1 + pad, y1 + pad, crs=C.CRS_PROC)
    return GeoBox.from_bbox(bb, resolution=resolution, tight=False)


def load_stac_raster(items, bands, bbox=None, resolution=C.RESOLUTION, crs=C.CRS_PROC,
                     groupby="solar_day", resampling="nearest", dtype=None, nodata=None,
                     geobox=None, chunks=None):
    """Load STAC COG assets onto the common analysis grid using odc-stac."""
    import odc.stac

    geobox = get_geobox(resolution) if geobox is None else geobox
    kw = dict(bands=bands, geobox=geobox, groupby=groupby, resampling=resampling,
              chunks=chunks or {"x": 2048, "y": 2048})
    if dtype:
        kw["dtype"] = dtype
    if nodata is not None:
        kw["nodata"] = nodata
    return odc.stac.load(items, **kw)


def load_sentinel1_date(date: str, bbox=C.LAGOS_BBOX, relative_orbit=C.S1_RELATIVE_ORBIT):
    """Load VV/VH gamma0 (linear power) for one acquisition date on one track.

    Returns an ``xarray.Dataset`` with bands ``vv`` and ``vh`` (float32,
    NaN outside the swath) on the 10 m UTM-31N grid.
    """
    items = [it for it in search_sentinel1(f"{date}/{date}", bbox=bbox)
             if it.properties.get("sat:relative_orbit") == relative_orbit]
    if not items:
        raise RuntimeError(f"No Sentinel-1 RTC item on {date} for relative orbit {relative_orbit}")
    ds = load_stac_raster(items, ["vv", "vh"], dtype="float32", nodata=np.nan)
    ds = ds.isel(time=0).compute()
    for b in ("vv", "vh"):
        ds[b] = ds[b].where(ds[b] > 0)  # non-positive power = no data / border
    ds.attrs["items"] = [it.id for it in items]
    return ds


def load_sentinel1_composite(window: str, out_dir: Path, bbox=C.LAGOS_BBOX,
                             relative_orbit=C.S1_RELATIVE_ORBIT, bands=("vv",)):
    """Temporal median of all acquisitions on one track within ``window``.

    Computed lazily with dask in 1024x1024 blocks and streamed to GeoTIFF
    (``<out_dir>/dry_median_<band>.tif``) to stay within modest RAM.  Only VV
    is needed by the analysis (alternative baseline).  Planetary Computer
    signed URLs expire after about an hour, so each band is loaded with
    freshly signed items.
    Returns the list of STAC item ids used.
    """
    import dask
    import rioxarray  # noqa: F401  (registers the .rio accessor)

    items = [it for it in search_sentinel1(window, bbox=bbox)
             if it.properties.get("sat:relative_orbit") == relative_orbit]
    # one item per acquisition (the catalogue can contain duplicates)
    seen, uniq = set(), []
    for it in sorted(items, key=lambda i: i.properties["datetime"]):
        key = it.properties["datetime"][:16]
        if key not in seen:
            seen.add(key)
            uniq.append(it)
    ids = [it.id for it in uniq]
    with dask.config.set(scheduler="threads", num_workers=4):
        for b in bands:
            fresh = [it for it in search_sentinel1(window, bbox=bbox) if it.id in ids]
            fresh = list({it.id: it for it in fresh}.values())
            ds = load_stac_raster(fresh, [b], dtype="float32", nodata=np.nan,
                                  chunks={"x": 1024, "y": 1024, "time": -1})
            med = ds[b].where(ds[b] > 0).median(dim="time", skipna=True).astype("float32")
            med.rio.write_crs(C.CRS_PROC).rio.write_nodata(np.nan).rio.to_raster(
                out_dir / f"dry_median_{b}.tif", compress="deflate", tiled=True, lock=True,
                compute=True)
    return [it.id for it in uniq]


def load_single_asset_collection(collection: str, asset: str, bbox=C.LAGOS_BBOX,
                                 resolution=C.RESOLUTION, resampling="nearest", **search_kw):
    """Mosaic a static collection (DEM, GSW, WorldCover) onto the processing grid."""
    cat = stac_client()
    items = list(cat.search(collections=[collection], bbox=bbox, **search_kw).item_collection())
    if not items:
        raise RuntimeError(f"No items in {collection} for {bbox}")
    # All tiles of a static product share one nominal date, so grouping by
    # solar day mosaics them into a single layer (first valid pixel wins).
    ds = load_stac_raster(items, [asset], resolution=resolution, resampling=resampling,
                          groupby="solar_day")
    da = ds[asset].isel(time=0).compute()
    da.attrs["items"] = [it.id for it in items]
    return da


# --------------------------------------------------------------------------
# Population (WorldPop)
# --------------------------------------------------------------------------
WORLDPOP_URLS = {
    # WorldPop Global2 R2025A, constrained, 100 m, 2025 estimate
    # (closest available reference year to the June 2026 event)
    "2025": "https://data.worldpop.org/GIS/Population/Global_2015_2030/R2025A/2025/NGA/v1/100m/constrained/nga_pop_2025_CN_100m_R2025A_v1.tif",
}


def download(url: str, out: Path, chunk=1 << 20) -> Path:
    if out.exists() and out.stat().st_size > 0:
        return out
    tmp = out.with_suffix(out.suffix + ".part")
    with requests.get(url, stream=True, timeout=120) as r:
        r.raise_for_status()
        with open(tmp, "wb") as fh:
            for block in r.iter_content(chunk):
                fh.write(block)
    tmp.replace(out)
    return out


def get_worldpop(year: str = "2025") -> Path:
    url = WORLDPOP_URLS[year]
    return download(url, C.DATA_RAW / Path(url).name)


def clip_raster_to_bbox(src_path: Path, out_path: Path, bbox=C.LAGOS_BBOX) -> Path:
    """Clip a (large, national) GeoTIFF to the Lagos envelope."""
    import rasterio
    from rasterio.windows import from_bounds

    if out_path.exists():
        return out_path
    with rasterio.open(src_path) as src:
        win = from_bounds(*bbox, transform=src.transform).round_offsets().round_lengths()
        data = src.read(1, window=win)
        prof = src.profile.copy()
        prof.update(height=data.shape[0], width=data.shape[1],
                    transform=src.window_transform(win), compress="deflate")
        with rasterio.open(out_path, "w", **prof) as dst:
            dst.write(data, 1)
    return out_path


# --------------------------------------------------------------------------
# Buildings (Microsoft Global ML Building Footprints)
# --------------------------------------------------------------------------
MS_BUILDINGS_INDEX = "https://minedbuildings.z5.web.core.windows.net/global-buildings/dataset-links.csv"


def _quadkeys_for_bbox(bbox, zoom=9):
    import mercantile

    return {mercantile.quadkey(t) for t in mercantile.tiles(*bbox, zooms=zoom)}


def get_ms_buildings(aoi: gpd.GeoDataFrame, bbox=C.LAGOS_BBOX) -> gpd.GeoDataFrame:
    """Download Microsoft building footprints for the Lagos envelope, clip to ``aoi``."""
    out = C.DATA_RAW / "ms_buildings_lagos.parquet"
    if out.exists():
        return gpd.read_parquet(out)
    idx = pd.read_csv(MS_BUILDINGS_INDEX, dtype={"QuadKey": str})
    qks = _quadkeys_for_bbox(bbox)
    sel = idx[(idx["Location"] == "Nigeria") & (idx["QuadKey"].isin(qks))]
    frames = []
    for url in sel["Url"]:
        raw = requests.get(url, timeout=300).content
        with gzip.open(io.BytesIO(raw), "rt") as fh:
            geoms = [shape(json.loads(line)["geometry"]) for line in fh]
        frames.append(gpd.GeoDataFrame(geometry=geoms, crs=C.CRS_GEO))
    gdf = pd.concat(frames, ignore_index=True)
    gdf = gpd.GeoDataFrame(gdf, crs=C.CRS_GEO)
    gdf = gdf[gdf.intersects(aoi.union_all())].reset_index(drop=True)
    gdf.to_parquet(out)
    return gdf


# --------------------------------------------------------------------------
# Roads (OpenStreetMap)
# --------------------------------------------------------------------------
ROAD_CLASSES = ["motorway", "trunk", "primary", "secondary", "tertiary",
                "motorway_link", "trunk_link", "primary_link", "secondary_link",
                "tertiary_link", "residential", "unclassified", "living_street", "service"]


def get_osm_roads(aoi: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    """OSM road centrelines inside ``aoi`` (EPSG:4326)."""
    out = C.DATA_RAW / "osm_roads_lagos.parquet"
    if out.exists():
        return gpd.read_parquet(out)
    import osmnx as ox

    ox.settings.requests_timeout = 600
    ox.settings.max_query_area_size = 50 * 1000 * 50 * 1000
    feats = ox.features_from_polygon(aoi.union_all(), tags={"highway": ROAD_CLASSES})
    feats = feats[feats.geometry.geom_type.isin(["LineString", "MultiLineString"])]
    keep = [c for c in ("highway", "name", "ref", "surface") if c in feats.columns]
    roads = feats[keep + ["geometry"]].reset_index()
    roads["highway"] = roads["highway"].astype(str)
    roads = gpd.GeoDataFrame(roads, crs=C.CRS_GEO)
    roads.to_parquet(out)
    return roads
