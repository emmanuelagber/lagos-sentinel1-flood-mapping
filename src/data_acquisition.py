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
from .retrieval import (AcquisitionError, acquire_all, atomic_output, check_expected_scenes,
                        download_verified, redact_url, remove_stale_parts, retry_call,
                        select_unique_items, sha256_file)
from . import raster_io as R

# --------------------------------------------------------------------------
# Administrative boundaries
# --------------------------------------------------------------------------

def geoboundaries_meta(level: str) -> dict:
    """Return the geoBoundaries API metadata record for Nigeria at ``level``."""
    def get(_n):
        r = requests.get(C.GEOBOUNDARIES_API.format(level=level), timeout=60)
        r.raise_for_status()
        return r.json()
    return retry_call(get, what=f"geoBoundaries metadata {level}")


def get_boundaries(level: str = "ADM1") -> gpd.GeoDataFrame:
    """Download (once) and return Nigerian geoBoundaries for ``level``."""
    out = C.DATA_RAW / f"geoBoundaries_NGA_{level}.gpkg"
    meta_out = C.DATA_RAW / f"geoBoundaries_NGA_{level}_meta.json"
    if not out.exists():
        meta = geoboundaries_meta(level)
        raw = C.DATA_RAW / f"geoBoundaries_NGA_{level}.geojson"
        download_verified(lambda n: meta["gjDownloadURL"], raw, what=f"geoBoundaries {level}")
        gdf = gpd.read_file(raw)
        with atomic_output(out) as tmp:
            gdf.to_file(tmp, driver="GPKG")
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


def resolve_item(item_id: str, collection: str = C.S1_COLLECTION):
    """Fetch one STAC item by id with a *fresh* signature (SAS tokens expire)."""
    found = list(stac_client().search(collections=[collection], ids=[item_id]).item_collection())
    if not found:
        raise AcquisitionError(f"STAC item {item_id} not found in {collection}")
    return found[0]


def _load_sentinel1_date_once(date: str, bbox, relative_orbit):
    items = select_unique_items(search_sentinel1(f"{date}/{date}", bbox=bbox), relative_orbit)
    if not items:
        raise AcquisitionError(f"No Sentinel-1 RTC item on {date} for relative orbit {relative_orbit}")
    ds = load_stac_raster(items, ["vv", "vh"], dtype="float32", nodata=np.nan)
    ds = ds.isel(time=0).compute()
    for b in ("vv", "vh"):
        ds[b] = ds[b].where(ds[b] > 0)  # non-positive power = no data / border
    ds.attrs["items"] = [it.id for it in items]
    return ds


def load_sentinel1_date(date: str, bbox=C.LAGOS_BBOX, relative_orbit=C.S1_RELATIVE_ORBIT,
                        attempts: int = 5):
    """Load VV/VH gamma0 (linear power) for one acquisition date on one track.

    Returns an ``xarray.Dataset`` with bands ``vv`` and ``vh`` (float32,
    NaN outside the swath) on the 10 m UTM-31N grid. The whole read is retried
    (bounded, exponential backoff); every attempt searches the catalogue again, so
    the COG URLs are freshly signed. Raises ``AcquisitionError`` when exhausted.
    """
    return retry_call(lambda n: _load_sentinel1_date_once(date, bbox, relative_orbit),
                      what=f"Sentinel-1 RTC {date}", attempts=attempts, retry_on=(Exception,))


def validate_cog(path: Path) -> None:
    """Raise if ``path`` is not a readable GeoTIFF (opens it and reads the first
    and last 512 x 512 windows, which catches truncated downloads)."""
    import rasterio
    from rasterio.windows import Window

    with rasterio.open(path) as s:
        if s.count < 1 or s.width < 1 or s.height < 1:
            raise ValueError("empty raster")
        n = 512
        s.read(1, window=Window(0, 0, min(n, s.width), min(n, s.height)))
        s.read(1, window=Window(max(0, s.width - n), max(0, s.height - n),
                                min(n, s.width), min(n, s.height)))


S1_LOCAL = C.DATA_RAW / "s1_rtc"


def local_scene_path(item_id: str, band: str, folder: Path | None = None) -> Path:
    return (folder or S1_LOCAL) / f"{item_id}_{band}.tif"


def download_scene_band(item_id: str, band: str, folder: Path | None = None, attempts: int = 5,
                        **kw) -> dict:
    """Download one provider-processed RTC COG (one band) to local disk.

    Each attempt re-resolves the STAC item, so the signed URL is always fresh.
    The file is written to ``<name>.part`` with HTTP-Range resume, size and
    readability checks, then renamed atomically. This is the same provider
    product as the remote read; no original GRD product is involved.
    """
    dest = local_scene_path(item_id, band, folder)
    dest.parent.mkdir(parents=True, exist_ok=True)
    seen = {}

    def url(_n):
        href = resolve_item(item_id).assets[band].href
        seen["href"] = redact_url(href)
        return href

    info = download_verified(url, dest, what=f"{item_id} [{band}]", attempts=attempts,
                             validate=validate_cog, **kw)
    info.update(item_id=item_id, band=band, file=dest.name, href=seen.get("href", "(cached)"))
    return info


S1_CROPS = C.DATA_RAW / "s1_rtc_crops"


def crop_path(item_id: str, band: str, folder: Path | None = None) -> Path:
    return (folder or S1_CROPS) / f"{item_id}_{band}.tif"


def _validate_crop(path: Path, gb) -> None:
    import rasterio

    validate_cog(path)
    with rasterio.open(path) as s:
        if (s.height, s.width) != tuple(gb.shape):
            raise ValueError(f"crop shape {(s.height, s.width)} != analysis grid {tuple(gb.shape)}")
        if not np.isfinite(s.read(1, out_shape=(s.height // 8, s.width // 8))).any():
            raise ValueError("crop has no valid pixels")


def fetch_scene_crop(item_id: str, band: str, gb, folder: Path | None = None,
                     attempts: int = 5, sleep=None, log=print) -> dict:
    """Read one scene's ``band`` on the analysis grid and cache it as a local GeoTIFF.

    This is the *same* remote read as before (odc-stac, nearest neighbour, whole-pixel
    aligned grid, ``value > 0`` mask) but made fail-safe per scene: every attempt
    resolves the STAC item again (fresh signature), a failure retries with
    exponential backoff, and the crop is written to ``.part`` then renamed after it
    has been re-opened and checked. An existing valid crop is reused.
    """
    import time
    from . import raster_io as R

    sleep = sleep or time.sleep
    dest = crop_path(item_id, band, folder)
    dest.parent.mkdir(parents=True, exist_ok=True)
    info = {"item_id": item_id, "band": band, "file": dest.name, "mode": "window-crop"}
    if dest.exists():
        try:
            _validate_crop(dest, gb)
            return {**info, "cached": True, "attempts_used": 0, "bytes": dest.stat().st_size,
                    "sha256": sha256_file(dest)}
        except Exception:
            log(f"[cache] {item_id}: cached crop failed validation; re-reading")
            dest.unlink()
    used = {}

    def once(n):
        used["n"] = n
        it = resolve_item(item_id)                    # fresh signed URLs every attempt
        used["href"] = redact_url(it.assets[band].href)
        ds = load_stac_raster([it], [band], dtype="float32", nodata=np.nan, geobox=gb)
        a = ds[band].isel(time=0).compute().values
        a = np.where(a > 0, a, np.nan).astype("float32")
        R.write(a, dest, gb, units="gamma0 linear power", item=item_id, band=band)  # atomic
        try:
            _validate_crop(dest, gb)
        except Exception as e:
            dest.unlink(missing_ok=True)
            raise OSError(f"written crop failed validation: {e}") from None

    retry_call(once, what=f"{item_id} [{band}]", attempts=attempts, retry_on=(Exception,),
               sleep=sleep, log=log)
    return {**info, "cached": False, "attempts_used": used["n"], "href": used["href"],
            "bytes": dest.stat().st_size, "sha256": sha256_file(dest)}


def median_of_crops(paths, out: Path, gb, tags: dict) -> None:
    """Pixel-wise NaN-aware median of co-registered crops, written atomically.

    Row strips keep memory low; the result is the same statistic as
    ``xarray.median(dim='time', skipna=True)`` (mean of the two middle values for
    an even count). Order of ``paths`` does not affect the result.
    """
    import warnings
    import rasterio
    from rasterio.windows import Window

    srcs = [rasterio.open(p) for p in paths]
    try:
        h, w = gb.shape.y, gb.shape.x
        prof = R.grid_profile(gb)
        with atomic_output(Path(out)) as tmp:
            with rasterio.open(tmp, "w", **prof) as dst:
                for r0 in range(0, h, 512):
                    win = Window(0, r0, w, min(512, h - r0))
                    stack = np.stack([s.read(1, window=win) for s in srcs])
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore", RuntimeWarning)   # all-NaN columns -> NaN
                        med = np.nanmedian(stack, axis=0).astype("float32")
                    dst.write(med, 1, window=win)
                dst.update_tags(**{k: str(v) for k, v in tags.items()})
    finally:
        for s in srcs:
            s.close()


def load_sentinel1_composite(window: str, out_dir: Path, bbox=C.LAGOS_BBOX,
                             relative_orbit=C.S1_RELATIVE_ORBIT, bands=("vv",),
                             expected_ids=C.DRY_BASELINE_ITEMS, crop_folder: Path | None = None,
                             mode: str = "window"):
    """Temporal median of all acquisitions on one track within ``window``.

    Why this is built as it is: a single remote COG read that fails part-way (for
    example ``_TIFFPartialReadStripArray ... strile``) used to abort the whole
    lazily-evaluated dask graph. Now:

    1. the scene list is resolved from STAC (retried) and must equal ``expected_ids``;
    2. **every** scene is fetched on its own with ``fetch_scene_crop`` (fresh signing,
       bounded retries, atomic local cache); all scenes are attempted and, if any
       fail, the function raises *before* any composite is written;
    3. the median is computed from the local crops (``median_of_crops``);
    4. ``dry_median_<band>.tif`` is written via ``.part`` + atomic rename together with
       ``dry_median_<band>.provenance.json`` (scene ids, sizes, sha256, URLs without
       tokens); the scene ids are also embedded as a GeoTIFF tag.

    ``mode="full"`` is a fallback for a persistently failing remote range read: it
    first downloads each complete provider RTC COG (about 2 GB per scene and band)
    and reads the crop from the local file. It is the same provider product and the
    same processing; no original GRD is involved.

    Returns the item ids used, sorted by acquisition time.
    """
    out_dir = Path(out_dir)
    remove_stale_parts(out_dir)
    items = retry_call(lambda n: select_unique_items(search_sentinel1(window, bbox=bbox), relative_orbit),
                       what=f"STAC search {window}", retry_on=(Exception,))
    ids = [it.id for it in items]
    if expected_ids:
        check_expected_scenes(ids, expected_ids)
    if not ids:
        raise AcquisitionError(f"No scenes found for {window}")
    gb = get_geobox()
    for b in bands:
        def per_scene(i, b=b):
            if mode == "full":
                d = download_scene_band(i, b, S1_LOCAL)
                return {**d, **fetch_scene_crop_local(i, b, gb, crop_folder), "mode": "full-download"}
            return fetch_scene_crop(i, b, gb, crop_folder)
        got = acquire_all(ids, per_scene)
        out = out_dir / f"dry_median_{b}.tif"
        median_of_crops([crop_path(i, b, crop_folder) for i in ids], out, gb,
                        {"statistic": "median", "band": b, "window": window, "items": ";".join(ids),
                         "units": "gamma0 linear power"})
        prov = {"product": f"{C.S1_COLLECTION} (provider RTC gamma0, linear power)", "band": b,
                "statistic": "median", "mask": "value > 0 (else NaN); NaN-aware median", "window": window,
                "relative_orbit": relative_orbit, "retrieval_mode": mode,
                "created_utc": pd.Timestamp.now("UTC").strftime("%Y-%m-%dT%H:%M:%SZ"),
                "scenes": [{"order": k + 1, "acquired_utc": it.properties["datetime"], **got[it.id]}
                           for k, it in enumerate(items)]}
        with atomic_output(out_dir / f"dry_median_{b}.provenance.json") as tmpj:
            tmpj.write_text(json.dumps(prov, indent=2))
    return ids


def fetch_scene_crop_local(item_id: str, band: str, gb, crop_folder: Path | None = None) -> dict:
    """Fallback path: cut the analysis-grid crop out of an already downloaded full COG."""
    it = resolve_item(item_id).clone()
    it.assets[band].href = str(local_scene_path(item_id, band))
    ds = load_stac_raster([it], [band], dtype="float32", nodata=np.nan, geobox=gb)
    a = ds[band].isel(time=0).compute().values
    a = np.where(a > 0, a, np.nan).astype("float32")
    dest = crop_path(item_id, band, crop_folder)
    dest.parent.mkdir(parents=True, exist_ok=True)
    R.write(a, dest, gb, units="gamma0 linear power", item=item_id, band=band)
    _validate_crop(dest, gb)
    return {"crop_file": dest.name, "crop_sha256": sha256_file(dest)}


def load_single_asset_collection(collection: str, asset: str, bbox=C.LAGOS_BBOX,
                                 resolution=C.RESOLUTION, resampling="nearest", **search_kw):
    """Mosaic a static collection (DEM, GSW, WorldCover) onto the processing grid."""
    cat = stac_client()
    items = list(cat.search(collections=[collection], bbox=bbox, **search_kw).item_collection())
    if not items:
        raise RuntimeError(f"No items in {collection} for {bbox}")
    # All tiles of a static product share one nominal date, so grouping by
    # solar day mosaics them into a single layer (first valid pixel wins).
    def read(_n):
        fresh = list(stac_client().search(collections=[collection], bbox=bbox, **search_kw).item_collection())
        ds = load_stac_raster(fresh, [asset], resolution=resolution, resampling=resampling,
                              groupby="solar_day")
        return ds[asset].isel(time=0).compute()
    da = retry_call(read, what=f"{collection}/{asset}", retry_on=(Exception,))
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
    """Resumable, retried, size-checked download (``.part`` + atomic rename)."""
    download_verified(lambda n: url, out, what=Path(url).name, chunk=chunk)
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
        with atomic_output(out_path) as tmp:
            with rasterio.open(tmp, "w", **prof) as dst:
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
    idx_file = C.DATA_RAW / "ms_buildings_dataset-links.csv"
    download_verified(lambda n: MS_BUILDINGS_INDEX, idx_file, what="MS buildings index")
    idx = pd.read_csv(idx_file, dtype={"QuadKey": str})
    qks = _quadkeys_for_bbox(bbox)
    sel = idx[(idx["Location"] == "Nigeria") & (idx["QuadKey"].isin(qks))]
    frames = []
    for url in sel["Url"]:
        gz = C.DATA_RAW / "ms_buildings_tiles" / Path(url.split("?")[0]).name
        gz.parent.mkdir(parents=True, exist_ok=True)

        def _check(p):
            with gzip.open(p, "rb") as fh:       # reads to the end: detects truncation
                while fh.read(1 << 24):
                    pass
        download_verified(lambda n, u=url: u, gz, what=f"MS buildings {gz.name}", validate=_check)
        with gzip.open(gz, "rt") as fh:
            geoms = [shape(json.loads(line)["geometry"]) for line in fh]
        frames.append(gpd.GeoDataFrame(geometry=geoms, crs=C.CRS_GEO))
    gdf = pd.concat(frames, ignore_index=True)
    gdf = gpd.GeoDataFrame(gdf, crs=C.CRS_GEO)
    gdf = gdf[gdf.intersects(aoi.union_all())].reset_index(drop=True)
    with atomic_output(out) as tmp:
        gdf.to_parquet(tmp)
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
    poly = aoi.union_all()
    feats = retry_call(lambda n: ox.features_from_polygon(poly, tags={"highway": ROAD_CLASSES}),
                       what="OSM roads (Overpass)", attempts=4, base=15, retry_on=(Exception,))
    feats = feats[feats.geometry.geom_type.isin(["LineString", "MultiLineString"])]
    keep = [c for c in ("highway", "name", "ref", "surface") if c in feats.columns]
    roads = feats[keep + ["geometry"]].reset_index()
    roads["highway"] = roads["highway"].astype(str)
    roads = gpd.GeoDataFrame(roads, crs=C.CRS_GEO)
    with atomic_output(out) as tmp:
        roads.to_parquet(tmp)
    return roads
