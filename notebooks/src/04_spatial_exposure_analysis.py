# %% [markdown]
# # 04 · Spatial exposure and terrain analysis
#
# **Definition used throughout.** *Exposure* = spatial coincidence of people, buildings or roads with the water surface mapped at the 30 June 2026 overpass. It is **not** a count of people affected or displaced, of damaged buildings or of closed roads. In addition, the SAR map under-detects flooding inside dense built-up areas (notebook 03, notebook 05), so the figures below describe exposure to the *detectable, open-water* part of the flood and should be read as lower-bound indications for the urban core.
#
# Data:
# * **Population:** WorldPop Global2 R2025A, 2025, constrained (people are only allocated to settled/built cells), 100 m (3 arc-second), CC BY 4.0.
# * **Buildings:** Microsoft Global ML Building Footprints (ODbL). Footprints are machine-extracted from satellite imagery of varying dates; completeness in Lagos is good but not total, and buildings constructed after the source imagery are missing.
# * **Roads:** OpenStreetMap highway centrelines (ODbL), downloaded via the Overpass API; road *width* is not represented.
# * **Terrain:** Copernicus DEM GLO-30 (a digital *surface* model).

# %%
import sys, json, gc
from pathlib import Path
sys.path.insert(0, str(Path.cwd().parent))
import numpy as np, pandas as pd, geopandas as gpd, matplotlib.pyplot as plt, rasterio
from rasterio.features import rasterize
from scipy import ndimage
from src import (config as C, data_acquisition as D, raster_io as R, exposure_analysis as E,
                 terrain_analysis as T, visualisation as V)
gb = D.get_geobox(); RES = C.RESOLUTION
state = D.get_lagos_state(); lgas = D.get_lagos_lgas()
st = state.to_crs(C.CRS_PROC); lg = lgas.to_crs(C.CRS_PROC)
st_mask = R.rasterize_polygons(state, gb).astype(bool)
domain = R.read(C.DATA_PROC / "analysis_domain.tif") == 1
fl_raw = R.read(C.DATA_PROC / "flood_extent_20260630.tif")
flood = fl_raw == 1
del fl_raw
area_corr = E.pixel_area_correction(gb.affine, st_mask.shape, C.CRS_PROC).astype("float32")
km2 = lambda m: E.mask_area_km2(m, RES, area_corr)
occ = R.read(C.DATA_INT / "jrc_gsw_occurrence.tif").astype("int16"); occ = np.where(occ > 100, 0, occ)
wc = R.read(C.DATA_INT / "esa_worldcover_2021.tif")
from src import flood_detection as F
perm = F.reference_water(occ, wc, C.JRC_PERMANENT_OCCURRENCE)  # JRC >= 80 % or WorldCover water
print(f"mapped inundation: {km2(flood):.2f} km2 in an analysed area of {km2(domain):.1f} km2")
b = st.total_bounds; bounds = (b[0] - 1500, b[1] - 1500, b[2] + 1500, b[3] + 1500)
FD = 5
def block_mean(a, f=FD):
    h, w = (a.shape[0] // f) * f, (a.shape[1] // f) * f
    return a[:h, :w].reshape(h // f, f, w // f, f).mean(axis=(1, 3))
h_, w_ = (st_mask.shape[0] // FD) * FD, (st_mask.shape[1] // FD) * FD
ext_d = (gb.affine.c, gb.affine.c + w_ * RES, gb.affine.f - h_ * RES, gb.affine.f)
ffrac_d = block_mean(flood.astype("float32"))

# %% [markdown]
# ## A. Population exposure
# The 10 m flood mask is aggregated to the 100 m WorldPop grid as the *fraction* of each cell mapped as inundated. Three estimators bracket the uncertainty introduced by the unknown distribution of people within a 100 m cell:
# * **areal-weighted (central):** Σ population × inundated fraction (assumes uniform distribution within the cell);
# * **any overlap (upper bound):** Σ population of cells with any inundated pixel;
# * **majority (conservative):** Σ population of cells ≥ 50 % inundated.
#
# Only cells whose area is ≥ 50 % inside the analysis domain are counted.

# %%
pop_path = C.DATA_RAW / "worldpop_2025_lagos_100m.tif"
with rasterio.open(pop_path) as src:
    pop = src.read(1).astype("float64"); pprof = src.profile
    pop[pop == src.nodata] = np.nan
pprof.update(height=pop.shape[0], width=pop.shape[1])
state_cells = rasterize([(state.geometry.iloc[0], 1)], out_shape=pop.shape, transform=pprof["transform"], dtype="uint8").astype(bool)
fl_frac = E.flood_fraction_on_grid(flood, gb.affine, C.CRS_PROC, pprof)
dom_frac = E.flood_fraction_on_grid(domain, gb.affine, C.CRS_PROC, pprof)
pop_state = np.where(state_cells, pop, np.nan)
pexp = E.population_exposure(pop_state, fl_frac, dom_frac)
pexp = {"population_lagos_state_worldpop2025": float(np.nansum(pop_state)), **pexp}
pd.Series(pexp).round(0).to_csv(C.OUT_STATS / "population_exposure.csv")
pd.Series(pexp).map("{:,.0f}".format)

# %%
lga_cells = rasterize([(g, i + 1) for i, g in enumerate(lgas.geometry)], out_shape=pop.shape, transform=pprof["transform"], dtype="uint8")
p_ok = np.where(np.isfinite(pop) & (dom_frac > 0.5), pop, 0.0)
rows = []
for i, n in enumerate(lgas.shapeName):
    m = lga_cells == i + 1
    rows.append({"LGA": n, "population_analysed": p_ok[m].sum(), "exposed_areal_weighted": (p_ok * fl_frac)[m].sum(),
                 "exposed_any_overlap": p_ok[m & (fl_frac > 0)].sum(), "exposed_majority_cell": p_ok[m & (fl_frac >= 0.5)].sum()})
pop_lga = pd.DataFrame(rows)
pop_lga["share_exposed_central"] = pop_lga.exposed_areal_weighted / pop_lga.population_analysed.where(pop_lga.population_analysed > 0)
pop_lga = pop_lga.sort_values("exposed_areal_weighted", ascending=False).reset_index(drop=True)
pop_lga.round(4).to_csv(C.OUT_STATS / "population_exposure_by_lga.csv", index=False)
pop_lga.round(3)

# %% [markdown]
# ## B. Building exposure

# %%
bld = D.get_ms_buildings(state)
bld = bld.to_crs(C.CRS_PROC)
cx, cy = bld.geometry.centroid.x.values, bld.geometry.centroid.y.values
bld["in_domain"] = E.sample_mask_at_points(domain, gb.affine, cx, cy)
bld = bld[bld["in_domain"]].reset_index(drop=True)
bld["centroid_in_flood"] = E.sample_mask_at_points(flood, gb.affine, bld.geometry.centroid.x.values, bld.geometry.centroid.y.values)
# intersection test via the rasterised flood: a footprint "intersects" if any of its pixels (all_touched) is flooded
polys = gpd.read_file(C.DATA_PROC / "flood_extent_20260630.gpkg").to_crs(C.CRS_PROC)
cand = gpd.sjoin(bld[["geometry"]], polys[["geometry"]], how="inner", predicate="intersects")
bld["intersects_flood"] = bld.index.isin(cand.index.unique())
bld["footprint_m2"] = bld.to_crs(C.CRS_EQUAL_AREA).area
bexp = {"buildings_in_analysis_domain": int(len(bld)),
        "buildings_centroid_in_flood": int(bld.centroid_in_flood.sum()),
        "buildings_intersecting_flood": int(bld.intersects_flood.sum())}
bexp["share_centroid"] = bexp["buildings_centroid_in_flood"] / bexp["buildings_in_analysis_domain"]
bexp["share_intersecting"] = bexp["buildings_intersecting_flood"] / bexp["buildings_in_analysis_domain"]
pd.Series(bexp).to_csv(C.OUT_STATS / "building_exposure.csv")
bld_zone = gpd.sjoin(bld[["geometry", "centroid_in_flood", "intersects_flood"]].set_geometry(bld.geometry.centroid),
                     lg[["shapeName", "geometry"]], how="left", predicate="within")
b_lga = bld_zone.groupby("shapeName").agg(buildings=("intersects_flood", "size"), centroid_in_flood=("centroid_in_flood", "sum"),
                                         intersecting_flood=("intersects_flood", "sum")).reset_index().rename(columns={"shapeName": "LGA"})
b_lga["share_intersecting"] = b_lga.intersecting_flood / b_lga.buildings
b_lga = b_lga.sort_values("intersecting_flood", ascending=False)
b_lga.to_csv(C.OUT_STATS / "building_exposure_by_lga.csv", index=False)
bld.loc[bld.intersects_flood, ["geometry", "centroid_in_flood", "footprint_m2"]].to_crs(C.CRS_GEO).to_file(
    C.DATA_PROC / "exposed_buildings.gpkg", driver="GPKG")
display(pd.Series(bexp)); b_lga.head(10)

# %% [markdown]
# ## C. Road exposure

# %%
roads = D.get_osm_roads(state).to_crs(C.CRS_PROC)
mid = roads.geometry.interpolate(0.5, normalized=True)
roads = roads[E.sample_mask_at_points(domain, gb.affine, mid.x.values, mid.y.values) |
              E.sample_mask_at_points(domain, gb.affine, roads.geometry.centroid.x.values, roads.geometry.centroid.y.values)].copy()
roads["length_m"] = roads.to_crs(C.CRS_EQUAL_AREA).length
inter = E.road_exposure(roads, polys, C.CRS_PROC)
CLASS = {"motorway": "Motorway/trunk", "trunk": "Motorway/trunk", "motorway_link": "Motorway/trunk", "trunk_link": "Motorway/trunk",
         "primary": "Primary", "primary_link": "Primary", "secondary": "Secondary", "secondary_link": "Secondary",
         "tertiary": "Tertiary", "tertiary_link": "Tertiary"}
roads["class"] = roads.highway.map(CLASS).fillna("Local (residential/service/unclassified)")
inter["class"] = inter.highway.map(CLASS).fillna("Local (residential/service/unclassified)")
r_tab = roads.groupby("class").length_m.sum().div(1000).rename("network_km").to_frame()
r_tab["inundated_km"] = inter.groupby("class").length_m.sum().div(1000)
r_tab["segments_touching_flood"] = inter.groupby("class").road_id.nunique()
r_tab = r_tab.fillna(0)
r_tab.loc["Total"] = r_tab.sum()
r_tab["share_inundated"] = r_tab.inundated_km / r_tab.network_km
r_tab.round(3).to_csv(C.OUT_STATS / "road_exposure.csv")
inter[["highway", "class", "length_m", "geometry"]].to_crs(C.CRS_GEO).to_file(C.DATA_PROC / "inundated_road_segments.gpkg", driver="GPKG")
r_tab.round(3)

# %%
if "name" in inter.columns:
    top_named = inter.dropna(subset=["name"]).groupby(["name", "class"]).length_m.sum().sort_values(ascending=False).head(15).div(1000).round(3).rename("length_km")
    top_named.to_csv(C.OUT_STATS / "road_exposure_top_named.csv")
    display(top_named)

# %% [markdown]
# ## D. Exposure by LGA (combined table)

# %%
lga_area = pd.read_csv(C.OUT_STATS / "inundation_by_lga.csv")
comb = lga_area[["LGA", "analysed_area_km2", "inundated_km2", "inundated_share_of_analysed"]] \
    .merge(pop_lga[["LGA", "exposed_areal_weighted", "exposed_any_overlap"]], on="LGA", how="left") \
    .merge(b_lga[["LGA", "intersecting_flood"]], on="LGA", how="left")
rl = gpd.sjoin(inter.set_geometry(inter.geometry.centroid)[["length_m", "geometry"]], lg[["shapeName", "geometry"]], predicate="within")
comb = comb.merge(rl.groupby("shapeName").length_m.sum().div(1000).rename("road_km_inundated").reset_index().rename(columns={"shapeName": "LGA"}),
                  on="LGA", how="left").fillna(0)
comb = comb.rename(columns={"exposed_areal_weighted": "pop_exposed_central", "exposed_any_overlap": "pop_exposed_upper",
                            "intersecting_flood": "buildings_intersecting"}).sort_values("inundated_km2", ascending=False)
comb.round(3).to_csv(C.OUT_STATS / "exposure_by_lga.csv", index=False)
comb.round(2)

# %% [markdown]
# ## F. Sensitivity of the exposure figures
# The exposure counts above depend on (i) the exact position of the 10 m flood edges and (ii) which flood-map definition is used. Neither is a measurement error that can be estimated from the data, so both are reported as ranges:
# * **Positional:** the flood polygons are buffered outwards by 10 m and 20 m (one and two pixels), and shifted by 20 m in eight directions. Sentinel-1 RTC geolocation is usually better than one pixel, but building footprints and OSM centrelines carry their own offsets of several metres. Because buildings and roads sit mostly *next to* rather than *inside* open water, small shifts change the counts strongly.
# * **Definitional:** exposure is recomputed for the stable core (pixels mapped in ≥ 15 of the 20 threshold configurations), the VV ∧ VH high-confidence layer, and the maps obtained with the 23 June 2026 and dry-season baselines (notebook 03). The alternative-baseline maps use their own valid-pixel domain.
#
# None of these variants is "the truth"; the spread shows how much the headline numbers depend on choices that cannot be validated without ground reference.

# %%
print(f"flood polygons: {len(polys):,}; invalid after make_valid: {int((~polys.geometry.is_valid).sum())}")
def n_bld(pl):
    return gpd.sjoin(bld[["geometry"]], pl[["geometry"]], how="inner", predicate="intersects").index.nunique()
def road_km(pl):
    return E.road_exposure(roads, pl, C.CRS_PROC)["length_m"].sum() / 1000
def gdf_of(geoms):
    return gpd.GeoDataFrame(geometry=geoms, crs=polys.crs)
sens = [{"type": "as published", "variant": "primary map (0 m)", "buildings_intersecting": n_bld(polys), "road_km": road_km(polys)}]
for d in (10, 20):
    g_ = gdf_of(polys.buffer(d))
    sens.append({"type": "positional", "variant": f"flood polygons buffered +{d} m", "buildings_intersecting": n_bld(g_), "road_km": road_km(g_)})
shifts = [(20, 0), (-20, 0), (0, 20), (0, -20), (20, 20), (-20, -20), (20, -20), (-20, 20)]
for dx, dy in shifts:
    g_ = gdf_of(polys.translate(dx, dy))
    sens.append({"type": "positional", "variant": f"shifted dx={dx:+d} m, dy={dy:+d} m", "buildings_intersecting": n_bld(g_), "road_km": road_km(g_)})
pos = pd.DataFrame(sens)
sh = pos[pos.variant.str.startswith("shifted")]
print(f"buildings: published {pos.buildings_intersecting[0]}, 20 m shifts {sh.buildings_intersecting.min()}–{sh.buildings_intersecting.max()}, "
      f"+10 m {pos.buildings_intersecting[1]}, +20 m {pos.buildings_intersecting[2]}")
print(f"roads km: published {pos.road_km[0]:.2f}, 20 m shifts {sh.road_km.min():.2f}–{sh.road_km.max():.2f}, "
      f"+10 m {pos.road_km[1]:.2f}, +20 m {pos.road_km[2]:.2f}")

# %%
freq_ = R.read(C.DATA_PROC / "flood_detection_frequency.tif")
variants = {"primary map": flood,
            "stable core (>= 15 of 20 threshold configurations)": (freq_ >= 15) & (freq_ != 255),
            "high-confidence VV and VH": R.read(C.DATA_PROC / "flood_extent_high_confidence_vv_vh.tif") == 1}
for f_, lab in [("flood_variant_baseline_20260623.tif", "23 June 2026 Sentinel-1A baseline"),
                ("flood_variant_baseline_dry_median.tif", "dry-season median baseline")]:
    if (C.DATA_PROC / f_).exists():
        variants[lab] = R.read(C.DATA_PROC / f_) == 1
del freq_
drows = []
for lab, m in variants.items():
    m = m & domain
    pl = polys if lab == "primary map" else E.mask_to_polygons(m, gb.affine, C.CRS_PROC)
    ff = E.flood_fraction_on_grid(m, gb.affine, C.CRS_PROC, pprof)
    pe_ = E.population_exposure(pop_state, ff, dom_frac)
    drows.append({"type": "definitional", "variant": lab, "km2": km2(m),
                  "pop_areal_weighted": pe_["exposed_areal_weighted"], "pop_majority_cell": pe_["exposed_majority_cell"],
                  "pop_any_overlap": pe_["exposed_any_overlap"], "buildings_intersecting": n_bld(pl), "road_km": road_km(pl)})
    del ff
defn = pd.DataFrame(drows)
exp_sens = pd.concat([pos, defn], ignore_index=True)
exp_sens.round(3).to_csv(C.OUT_STATS / "exposure_sensitivity.csv", index=False)
exp_sens.round(2)

# %% [markdown]
# ## Map 06 – Detected new open surface water, buildings and roads (spatial overlap)

# %%
SRC6 = ("Sentinel-1 RTC new open surface water (this study); Microsoft Global ML Building Footprints (ODbL); © OpenStreetMap contributors (ODbL); "
        "ESA WorldCover 2021; JRC GSW v1.3 (1984–2020); geoBoundaries (GRID3).")
fig, ax = V.map_frame(bounds, "Map 06 · Detected new open water, buildings and roads (spatial overlap)",
                      f"{bexp['buildings_intersecting_flood']:,} building footprints and {r_tab.loc['Total','inundated_km']:.1f} km of OSM roads overlap the new open surface water\n"
                      "detected by Sentinel-1 on 30 June 2026. Spatial overlap only, not confirmed impact.", width=9.5, text_scale=1.35, title_scale=1.12, top_in=1.3, bottom_in=2.05)
ax.imshow(np.where(block_mean(st_mask.astype('float32')) > 0, 1, 0), extent=ext_d, cmap=V.binary_cmap("#f6f4ef"), interpolation="nearest", zorder=0)
ax.imshow(block_mean((wc == 50).astype("float32")) > 0.5, extent=ext_d, cmap=V.binary_cmap("#dcd6cc"), interpolation="nearest", zorder=1)
ax.imshow(block_mean(perm.astype("float32")) > 0.5, extent=ext_d, cmap=V.binary_cmap("#b9d7ea"), interpolation="nearest", zorder=1)
major = roads[roads["class"] != "Local (residential/service/unclassified)"]
major.plot(ax=ax, color="#8c8c8c", lw=0.35, zorder=2)
fcm = plt.matplotlib.colors.LinearSegmentedColormap.from_list("f", [(1, 0.55, 0.45, 0.0), (1, 0.45, 0.35, 0.9)])
ax.imshow(np.where(ffrac_d > 0, np.clip(ffrac_d * 2, 0, 1), np.nan), extent=ext_d, cmap=fcm, vmin=0, vmax=1, interpolation="nearest", zorder=3)
inter.plot(ax=ax, color="#7a0177", lw=1.1, zorder=5)
ex_b = bld[bld.intersects_flood]
ax.scatter(ex_b.geometry.centroid.x, ex_b.geometry.centroid.y, s=0.6, color="black", lw=0, zorder=6)
V.fade_outside(ax, st, bounds, alpha=0.85)
st.boundary.plot(ax=ax, color="black", lw=1.0, zorder=7); lg.boundary.plot(ax=ax, color="#666", lw=0.35, zorder=7)
handles = [V.patch((1, 0.45, 0.35), "Detected new open surface water (30 Jun 2026)"),
           plt.Line2D([], [], marker="o", ls="", color="black", ms=3, label="Building footprint intersecting detected water"),
           plt.Line2D([], [], color="#7a0177", lw=1.5, label="OSM road within detected water (all classes)"),
           plt.Line2D([], [], color="#8c8c8c", lw=0.8, label="Major roads (motorway–tertiary)"),
           V.patch("#dcd6cc", "Built-up (WorldCover 2021)"), V.patch("#b9d7ea", "Reference (permanent) water")]
# 10 m detail inset: Ibeju-Lekki coastal corridor (densest exposure)
from pyproj import Transformer
from matplotlib.patches import Rectangle
tp = Transformer.from_crs("EPSG:4326", C.CRS_PROC, always_xy=True)
ix0, iy0 = tp.transform(3.955, 6.425); ix1, iy1 = tp.transform(4.065, 6.470)
ins = ax.inset_axes([0.005, 0.50, 0.30, 0.49])
c0, r0 = ~gb.affine * (ix0, iy1); c1, r1 = ~gb.affine * (ix1, iy0)
c0, r0, c1, r1 = int(c0), int(r0), int(c1), int(r1)
ins.imshow(np.ones((r1 - r0, c1 - c0)), extent=(ix0, ix1, iy0, iy1), cmap=V.binary_cmap("#f6f4ef"), vmin=0, vmax=1)
ins.imshow(flood[r0:r1, c0:c1], extent=(ix0, ix1, iy0, iy1), cmap=V.binary_cmap((1, 0.45, 0.35)), interpolation="nearest")
win_b = bld.cx[ix0:ix1, iy0:iy1]
win_b[~win_b.intersects_flood].plot(ax=ins, color="#9a948a", lw=0)
win_b[win_b.intersects_flood].plot(ax=ins, color="black", lw=0)
roads.cx[ix0:ix1, iy0:iy1].plot(ax=ins, color="#8c8c8c", lw=0.4)
inter.cx[ix0:ix1, iy0:iy1].plot(ax=ins, color="#7a0177", lw=1.6)
ins.set_xlim(ix0, ix1); ins.set_ylim(iy0, iy1); ins.set_xticks([]); ins.set_yticks([])
ins.set_xlabel(""); ins.set_ylabel("")
ins.text(0.01, 0.985, "Detail (10 m): Ibeju-Lekki\ncoastal corridor (grey =\nother buildings)",
         transform=ins.transAxes, fontsize=8, fontweight="bold", va="top", ha="left",
         bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.5), zorder=20)
V.add_scalebar(ins, location="lower right")
ax.add_patch(Rectangle((ix0, iy0), ix1 - ix0, iy1 - iy0, fill=False, ec="black", lw=0.9, zorder=9))
V.finish_map(fig, ax, SRC6, legend_handles=handles, ncol=2)
V.save(fig, "map06_infrastructure_exposure")

# %% [markdown]
# ## Map 07 – Modelled population overlapping detected water
# Modelled population overlapping detected water (areal-weighted estimator) summed on a 1 km grid, over WorldPop 2025 population density.

# %%
from rasterio.warp import reproject, Resampling
# WorldPop cell = 3 arc-seconds; its ground area at Lagos' latitude (for density display)
cell_km2 = (3 / 3600 * 111.32) * (3 / 3600 * 111.32 * np.cos(np.radians(6.5)))
exp_cell = np.where(np.isfinite(pop) & (dom_frac > 0.5), pop * fl_frac, 0)
# aggregate the exposed population to ~1 km (10 x 10 WorldPop cells), sum
f = 10
hh, ww = (exp_cell.shape[0] // f) * f, (exp_cell.shape[1] // f) * f
agg = exp_cell[:hh, :ww].reshape(hh // f, f, ww // f, f).sum(axis=(1, 3))
tr = pprof["transform"]
from pyproj import Transformer
to_p = Transformer.from_crs("EPSG:4326", C.CRS_PROC, always_xy=True)
ys, xs = np.nonzero(agg >= 1)
lon = tr.c + (xs + 0.5) * f * tr.a; lat = tr.f + (ys + 0.5) * f * tr.e
px, py = to_p.transform(lon, lat)
vals = agg[ys, xs]
# population density background reprojected onto the display grid
disp = np.full((h_ // FD, w_ // FD), np.nan, dtype="float32")
from affine import Affine
reproject(np.where(np.isfinite(pop), pop, 0).astype("float32"), disp, src_transform=tr, src_crs="EPSG:4326",
          dst_transform=Affine(RES * FD, 0, gb.affine.c, 0, -RES * FD, gb.affine.f), dst_crs=C.CRS_PROC, resampling=Resampling.average)
disp_dens = disp / cell_km2  # mean people per WorldPop cell -> people per km2
fig, ax = V.map_frame(bounds, "Map 07 · Modelled population overlapping detected new open water",
                      f"Circles: WorldPop 2025 modelled population overlapping detected water, per ~1 km cell.\n"
                      f"Total {pexp['exposed_areal_weighted']:,.0f} (central, areal-weighted); {pexp['exposed_majority_cell']:,.0f}–{pexp['exposed_any_overlap']:,.0f} (conservative–upper).\n"
                      "Spatial overlap only, not people affected or displaced.", width=9.5, text_scale=1.35, title_scale=1.12, top_in=1.6, bottom_in=1.85)
im = ax.imshow(np.where(disp > 0.05, disp_dens, np.nan), extent=(gb.affine.c, gb.affine.c + w_ * RES, gb.affine.f - h_ * RES, gb.affine.f),
               cmap="Greys", norm=plt.matplotlib.colors.LogNorm(vmin=100, vmax=50000), interpolation="nearest", alpha=0.8, zorder=1)
ax.imshow(block_mean(perm.astype("float32")) > 0.5, extent=ext_d, cmap=V.binary_cmap("#b9d7ea"), interpolation="nearest", zorder=1)
sc = ax.scatter(px, py, s=np.clip(vals, 0, None) ** 0.5 * 2.2, c=vals, cmap="YlOrRd", norm=plt.matplotlib.colors.LogNorm(vmin=1, vmax=max(vals.max(), 10)),
                edgecolor="#5a0000", lw=0.25, alpha=0.9, zorder=4)
V.fade_outside(ax, st, bounds, alpha=0.85)
st.boundary.plot(ax=ax, color="black", lw=1.0, zorder=6); lg.boundary.plot(ax=ax, color="#666", lw=0.35, zorder=6)
V.bottom_colorbar(fig, ax, sc, "modelled population overlapping\ndetected water, per ~1 km cell", x0=0.36, width=0.25)
V.bottom_colorbar(fig, ax, im, "population density\n(people/km², approx.)", x0=0.70, width=0.25)
V.finish_map(fig, ax, "WorldPop Global2 R2025A 2025 constrained 100 m (CC BY 4.0); Sentinel-1 new open surface water (this study); JRC GSW; geoBoundaries (GRID3).",
             legend_handles=[V.patch("#b9d7ea", "Reference (permanent) water")], ncol=1)
V.save(fig, "map07_population_overlap")
del exp_cell, disp; gc.collect()

# %% [markdown]
# ## E. Terrain analysis
# **Caveat.** Copernicus GLO-30 is a radar *surface* model (TanDEM-X, 2011–2015). Over dense buildings and tree canopy it is biased upwards relative to the ground, its vertical accuracy is metre-scale, and Lagos's relief is only a few tens of metres. Relationships below are descriptive associations, not causal attributions, and elevation alone is not a measure of flood susceptibility.

# %%
dem = R.read(C.DATA_INT / "dem_copernicus_glo30.tif")
slope = R.read(C.DATA_PROC / "slope_deg.tif")
land = domain & ~perm                       # analysed land (exclude permanent water)
dist = T.distance_to_mask(perm & st_mask, RES)
R.write(dist, C.DATA_PROC / "distance_to_permanent_water_m.tif", gb)
el_cmp = T.compare_groups(dem, flood, land)
sl_cmp = T.compare_groups(slope, flood, land)
di_cmp = T.compare_groups(dist, flood, land)
terr = pd.concat([el_cmp.assign(variable="elevation_m"), sl_cmp.assign(variable="slope_deg"), di_cmp.assign(variable="distance_to_perm_water_m")])
terr = terr[["variable", "group", "n", "mean", "std", "p05", "p25", "median", "p75", "p95", "prob_inundated_lower"]]
terr.round(3).to_csv(C.OUT_STATS / "terrain_comparison.csv", index=False)
terr.round(2)

# %% [markdown]
# `prob_inundated_lower` is the probability that a randomly chosen inundated pixel has a *lower* value than a randomly chosen non-inundated land pixel (0.5 = no difference; based on 200,000-pixel random samples). It is a robust effect size; classical p-values are not reported because millions of spatially autocorrelated pixels would make any difference "significant".

# %%
el_bins = [-5, 0, 2, 4, 6, 8, 10, 15, 20, 30, 50, 100]
di_bins = [0, 100, 250, 500, 1000, 2000, 5000, 10000, 50000]
eb = T.fraction_by_bins(dem, flood, land, el_bins); eb.to_csv(C.OUT_STATS / "inundation_by_elevation_band.csv", index=False)
db = T.fraction_by_bins(dist, flood, land, di_bins); db.to_csv(C.OUT_STATS / "inundation_by_distance_to_water.csv", index=False)
fig, axes = plt.subplots(1, 3, figsize=(13, 3.8))
rng = np.random.default_rng(0)
def samp(a, m, n=300000):
    v = a[m]; v = v[np.isfinite(v)]; return rng.choice(v, min(n, v.size), replace=False)
for lab, m, col in [("mapped as new open water", flood & land, "#e8412c"), ("not mapped (analysed land)", land & ~flood, "#7f7f7f")]:
    axes[0].hist(samp(dem, m), bins=np.arange(-5, 61, 1), density=True, histtype="step", lw=1.5, color=col, label=lab)
axes[0].set_xlabel("Copernicus DEM elevation (m, EGM2008)"); axes[0].set_ylabel("density"); axes[0].legend(fontsize=7)
axes[0].set_title("(a) Elevation distribution", fontsize=10, loc="left")
lbl = [f"{a:g}–{b:g}" for a, b in zip(eb.bin_low, eb.bin_high)]
axes[1].bar(range(len(eb)), 100 * eb.inundated_fraction, color="#e8412c")
axes[1].set_xticks(range(len(eb))); axes[1].set_xticklabels(lbl, rotation=60, fontsize=7)
axes[1].set_xlabel("elevation band (m)"); axes[1].set_ylabel("% of analysed land mapped")
axes[1].set_title("(b) Mapped share by elevation band", fontsize=10, loc="left")
lbl2 = [f"{a/1000:g}–{b/1000:g}" for a, b in zip(db.bin_low, db.bin_high)]
axes[2].bar(range(len(db)), 100 * db.inundated_fraction, color="#2b8cbe")
axes[2].set_xticks(range(len(db))); axes[2].set_xticklabels(lbl2, rotation=60, fontsize=7)
axes[2].set_xlabel("distance to permanent water (km)"); axes[2].set_ylabel("% of analysed land mapped")
axes[2].set_title("(c) Mapped share by distance to water", fontsize=10, loc="left")
fig.text(0.01, -0.02, "Sources: Copernicus DEM GLO-30 (© DLR/Airbus, provided under COPERNICUS by the EU and ESA); JRC GSW v1.3 (1984–2020); Sentinel-1 new open surface water (this study).", fontsize=7)
fig.tight_layout(); fig.savefig(C.OUT_FIGS / "terrain_relationships.png", dpi=250, bbox_inches="tight"); plt.show()
eb.round(4)

# %% [markdown]
# ## Maps 08 & 09 – Elevation and slope

# %%
SRC_T = "Copernicus DEM GLO-30 (© DLR e.V. 2010-2014 and © Airbus Defence and Space GmbH 2014-2018, provided under COPERNICUS by the EU and ESA); geoBoundaries (GRID3); JRC GSW."
for num, arr, title, sub, cmap, vmin, vmax, lab, fname in [
    (8, dem, "Map 08 · Elevation of Lagos State (Copernicus DEM GLO-30)",
     "Surface elevation above the EGM2008 geoid; the surface model includes buildings and canopy.\nBlack outline: new open surface water detected on 30 June 2026.",
     "terrain", -2, 60, "elevation (m)", "map08_elevation"),
    (9, slope, "Map 09 · Terrain slope (Horn method, Copernicus DEM GLO-30)",
     f"Slope at 10 m (DEM bilinearly resampled from 30 m); pixels > {C.SLOPE_MAX_DEG:g}° were excluded.\nBlack outline: new open surface water detected on 30 June 2026.",
     "YlGnBu", 0, 15, "slope (°)", "map09_slope")]:
    d = block_mean(np.where(st_mask, arr, np.nan).astype("float32"))
    fig, ax = V.map_frame(bounds, title, sub, width=9.5, text_scale=1.35, title_scale=1.12, top_in=1.3, bottom_in=1.85)
    im = ax.imshow(d, extent=ext_d, cmap=cmap, vmin=vmin, vmax=vmax, interpolation="nearest", zorder=1)
    ax.imshow(block_mean(perm.astype("float32")) > 0.5, extent=ext_d, cmap=V.binary_cmap("#4a7fb5"), interpolation="nearest", zorder=2)
    ax.contour(np.where(ffrac_d > 0.25, 1, 0), levels=[0.5], extent=(ext_d[0], ext_d[1], ext_d[3], ext_d[2]), colors="black",
               linewidths=0.4, origin="upper", zorder=3)
    V.fade_outside(ax, st, bounds, alpha=0.9)
    st.boundary.plot(ax=ax, color="black", lw=1.0, zorder=6); lg.boundary.plot(ax=ax, color="#444", lw=0.3, zorder=6)
    V.bottom_colorbar(fig, ax, im, lab, x0=0.70, width=0.25, extend="both")
    V.finish_map(fig, ax, SRC_T, legend_handles=[V.patch("#4a7fb5", "Reference (permanent) water"),
                 plt.Line2D([], [], color="black", lw=0.8, label="Detected new open surface water\n(outline of 50 m cells ≥ 25 % mapped)")], ncol=1)
    V.save(fig, fname)
del dem, slope, dist; gc.collect()

# %%
exposure_summary = {"population": pexp, "buildings": bexp,
                    "sensitivity": {"buildings_shift20m_min": int(sh.buildings_intersecting.min()), "buildings_shift20m_max": int(sh.buildings_intersecting.max()),
                                    "buildings_buffer10m": int(pos.buildings_intersecting[1]), "buildings_buffer20m": int(pos.buildings_intersecting[2]),
                                    "road_km_shift20m_min": float(sh.road_km.min()), "road_km_shift20m_max": float(sh.road_km.max()),
                                    "road_km_buffer10m": float(pos.road_km[1]), "road_km_buffer20m": float(pos.road_km[2])},
                    "roads_km_inundated": float(r_tab.loc["Total", "inundated_km"]), "roads_network_km": float(r_tab.loc["Total", "network_km"])}
json.dump(exposure_summary, open(C.OUT_STATS / "exposure_summary.json", "w"), indent=2, default=float)
exposure_summary
