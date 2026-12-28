"""Exposure of population, buildings and roads to the mapped inundation.

"Exposure" here means *spatial coincidence* with the mapped water surface at
the time of the satellite overpass.  It is not an estimate of people
affected, displaced or harmed, nor of damaged buildings or closed roads.
"""
from __future__ import annotations

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from pyproj import CRS, Transformer
from rasterio.features import shapes
from rasterio.warp import Resampling, reproject
from shapely.geometry import shape

from . import config as C


# --------------------------------------------------------------------------
# Area
# --------------------------------------------------------------------------

def pixel_area_correction(transform, shape_, crs, step: int = 64) -> np.ndarray:
    """True-area factor per pixel (ellipsoidal area / nominal grid area).

    UTM is conformal, not equal-area: the areal scale factor k^2 deviates from
    1 by up to ~0.1 % across Lagos.  We evaluate ``pyproj`` areal scale factors
    on a coarse lattice and interpolate, so reported areas are true
    (equal-area-equivalent) square kilometres.
    """
    from pyproj import Proj

    rows, cols = shape_
    rr = np.arange(0, rows, step)
    cc = np.arange(0, cols, step)
    xs = transform.c + (cc + 0.5) * transform.a
    ys = transform.f + (rr + 0.5) * transform.e
    X, Y = np.meshgrid(xs, ys)
    tr = Transformer.from_crs(crs, "EPSG:4326", always_xy=True)
    lon, lat = tr.transform(X, Y)
    f = Proj(CRS(crs)).get_factors(lon, lat)
    inv = 1.0 / np.asarray(f.areal_scale)
    from scipy.ndimage import zoom

    full = zoom(inv, (rows / inv.shape[0], cols / inv.shape[1]), order=1)
    return full[:rows, :cols]


def mask_area_km2(mask: np.ndarray, res: float, correction: np.ndarray | None = None) -> float:
    pa = res * res / 1e6
    if correction is None:
        return float(mask.sum() * pa)
    return float((mask * correction).sum() * pa)


# --------------------------------------------------------------------------
# Vectorisation
# --------------------------------------------------------------------------

def mask_to_polygons(mask: np.ndarray, transform, crs) -> gpd.GeoDataFrame:
    """Polygonise a boolean mask (8-connected) to a GeoDataFrame."""
    geoms = [shape(g) for g, v in shapes(mask.astype("uint8"), mask=mask, transform=transform,
                                         connectivity=8) if v == 1]
    gdf = gpd.GeoDataFrame(geometry=geoms, crs=crs)
    # Raster polygonisation can create self-touching rings (invalid in the OGC
    # sense); repair them so that overlay/intersection predicates are reliable.
    gdf["geometry"] = gdf.geometry.make_valid()
    gdf["area_m2"] = gdf.to_crs(C.CRS_EQUAL_AREA).area
    return gdf


# --------------------------------------------------------------------------
# Population
# --------------------------------------------------------------------------

def flood_fraction_on_grid(flood: np.ndarray, src_transform, src_crs, dst_profile) -> np.ndarray:
    """Aggregate a fine boolean mask to fractional cover on a coarser grid."""
    dst = np.zeros((dst_profile["height"], dst_profile["width"]), dtype="float32")
    reproject(flood.astype("float32"), dst, src_transform=src_transform, src_crs=src_crs,
              dst_transform=dst_profile["transform"], dst_crs=dst_profile["crs"],
              resampling=Resampling.average, src_nodata=None, dst_nodata=np.nan)
    return np.nan_to_num(dst, nan=0.0)


def population_exposure(pop: np.ndarray, flood_frac: np.ndarray, domain_frac: np.ndarray | None = None) -> dict:
    """Population coincident with inundation on the population grid.

    * ``areal_weighted``: sum(pop * flooded fraction) - assumes people are
      spread uniformly within each 100 m cell (central estimate).
    * ``any_overlap``: sum(pop) of cells with any inundated pixel - upper bound.
    * ``majority``: sum(pop) of cells >= 50 % inundated - conservative.
    """
    p = np.where(np.isfinite(pop) & (pop > 0), pop, 0.0)
    if domain_frac is not None:
        p = p * (domain_frac > 0.5)
    return {
        "population_in_domain": float(p.sum()),
        "exposed_areal_weighted": float((p * flood_frac).sum()),
        "exposed_any_overlap": float(p[flood_frac > 0].sum()),
        "exposed_majority_cell": float(p[flood_frac >= 0.5].sum()),
    }


# --------------------------------------------------------------------------
# Buildings and roads
# --------------------------------------------------------------------------

def sample_mask_at_points(mask: np.ndarray, transform, xs, ys) -> np.ndarray:
    inv = ~transform
    cols, rows = inv * (np.asarray(xs), np.asarray(ys))
    rows = np.floor(rows).astype(int)
    cols = np.floor(cols).astype(int)
    ok = (rows >= 0) & (rows < mask.shape[0]) & (cols >= 0) & (cols < mask.shape[1])
    out = np.zeros(len(rows), dtype=bool)
    out[ok] = mask[rows[ok], cols[ok]]
    return out


def building_exposure(buildings: gpd.GeoDataFrame, flood_polys: gpd.GeoDataFrame,
                      flood: np.ndarray, transform, crs) -> gpd.GeoDataFrame:
    """Flag buildings whose footprint intersects, or whose centroid falls in, inundation."""
    b = buildings.to_crs(crs).copy()
    cent = b.geometry.centroid
    b["centroid_in_flood"] = sample_mask_at_points(flood, transform, cent.x, cent.y)
    hits = gpd.sjoin(b[["geometry"]], flood_polys[["geometry"]], how="inner", predicate="intersects")
    b["intersects_flood"] = b.index.isin(hits.index.unique())
    return b


def road_exposure(roads: gpd.GeoDataFrame, flood_polys: gpd.GeoDataFrame, crs) -> gpd.GeoDataFrame:
    """Road segments clipped to inundation polygons, with lengths in metres."""
    r = roads.to_crs(crs)
    r = r[r.geometry.notna()].copy()
    r["road_id"] = np.arange(len(r))
    cols = ["road_id", "highway"] + (["name"] if "name" in r.columns else []) + ["geometry"]
    inter = gpd.overlay(r[cols], flood_polys[["geometry"]], how="intersection", keep_geom_type=True)
    inter["length_m"] = inter.to_crs(C.CRS_EQUAL_AREA).length  # LAEA length distortion < 0.1 % here
    return inter


def summarise_by_zone(zones: gpd.GeoDataFrame, zone_field: str, zone_raster: np.ndarray,
                      flood: np.ndarray, domain: np.ndarray, res: float,
                      correction: np.ndarray | None = None) -> pd.DataFrame:
    """Inundated area (km2) and share of analysed area per zone."""
    pa = res * res / 1e6
    w = correction if correction is not None else np.ones(flood.shape, dtype="float32")
    rows = []
    for i, name in enumerate(zones[zone_field], start=1):
        z = zone_raster == i
        rows.append({zone_field: name,
                     "zone_area_km2": float((z * w).sum() * pa),
                     "analysed_area_km2": float((z & domain).astype("float32").__mul__(w).sum() * pa),
                     "inundated_km2": float((z & flood).astype("float32").__mul__(w).sum() * pa)})
    df = pd.DataFrame(rows)
    df["analysed_share"] = df["analysed_area_km2"] / df["zone_area_km2"]
    df["inundated_share_of_analysed"] = df["inundated_km2"] / df["analysed_area_km2"].where(df["analysed_area_km2"] > 0)
    return df.sort_values("inundated_km2", ascending=False).reset_index(drop=True)
