# %% [markdown]
# # 03 · Flood extent extraction, threshold sensitivity and area statistics
#
# **Detection logic (change detection with automatic thresholds):**
#
# A pixel is mapped as *newly inundated at the time of the 30 June 2026 overpass* if all of the following hold:
#
# 1. **Open water after:** post-event VV γ⁰ < T_post (split-based Otsu threshold of the post image);
# 2. **Not open water before:** pre-event VV γ⁰ ≥ T_pre (split-based Otsu threshold of the pre image);
# 3. **Substantial darkening:** ΔVV = post − pre < −3 dB (a factor-of-two drop in backscattered power);
# 4. **Not reference (permanent) water:** JRC Global Surface Water occurrence < 80 % *and* not ESA WorldCover 2021 class 80 (see section 3 for why both are needed);
# 5. **Not steep:** slope ≤ 5° (Copernicus DEM);
# 6. **Not isolated:** part of a connected patch of ≥ 8 pixels (800 m², 8-connectivity).
#
# **Why VV for the primary map?** Smooth water is a specular reflector in both polarisations, but VV has a larger dynamic range between water and land, so the water/land contrast is higher. VH is less sensitive to wind roughening of water but noisier (closer to the noise floor over water). We test VH as an alternative and report agreement.
#
# **Why change detection rather than single-image thresholding?** Many surfaces in Lagos are dark in *any* image (permanent water, smooth tarmac, airport runways, sand, radar shadow behind tall buildings). Requiring a *decrease* relative to a pre-event image of identical geometry removes these persistent look-alikes.

# %%
import sys, json, gc
from pathlib import Path
sys.path.insert(0, str(Path.cwd().parent))
import numpy as np, pandas as pd, matplotlib.pyplot as plt, geopandas as gpd
from scipy import ndimage
from src import (config as C, data_acquisition as D, raster_io as R, preprocessing as P, flood_detection as F,
                 terrain_analysis as T, exposure_analysis as E, visualisation as V)
gb = D.get_geobox(); RES = C.RESOLUTION
state = D.get_lagos_state(); lgas = D.get_lagos_lgas()
st = state.to_crs(C.CRS_PROC); lg = lgas.to_crs(C.CRS_PROC)
st_mask = R.rasterize_polygons(state, gb).astype(bool)
ext = V.raster_extent(gb.affine, gb.shape)
area_corr = E.pixel_area_correction(gb.affine, st_mask.shape, C.CRS_PROC).astype("float32")
km2 = lambda m: E.mask_area_km2(m, RES, area_corr)   # true km2 of a boolean mask
print(f"pixel area correction factor range: {area_corr.min():.5f} - {area_corr.max():.5f}")

pre_vv = R.read(C.DATA_INT / "s1_pre_vv_db.tif"); post_vv = R.read(C.DATA_INT / "s1_post_vv_db.tif")
domain = st_mask & np.isfinite(pre_vv) & np.isfinite(post_vv)
occ = R.read(C.DATA_INT / "jrc_gsw_occurrence.tif").astype("int16")
occ = np.where(occ > 100, 0, occ)  # 255 = no observation (mostly open ocean, outside the state) -> treated as 0
dem = R.read(C.DATA_INT / "dem_copernicus_glo30.tif")
slope = T.slope_degrees(dem, RES)
R.write(slope, C.DATA_PROC / "slope_deg.tif", gb, units="degrees", method="Horn 1981 on Copernicus GLO-30 (bilinear to 10 m)")
del dem; gc.collect()
wc = R.read(C.DATA_INT / "esa_worldcover_2021.tif")
perm_jrc = occ >= C.JRC_PERMANENT_OCCURRENCE
perm = F.reference_water(occ, wc, C.JRC_PERMANENT_OCCURRENCE)
analysed_km2 = E.mask_area_km2(domain, RES, area_corr)
print(f"Analysis domain (Lagos State with valid pre+post SAR): {analysed_km2:,.1f} km2 "
      f"({domain.sum() / st_mask.sum():.1%} of the state grid); permanent water in domain: {E.mask_area_km2(domain & perm, RES, area_corr):,.1f} km2")

# %% [markdown]
# ## 1. Automatic thresholds (split-based Otsu)
# The state is tiled into 256 × 256-pixel tiles (2.56 km). Tiles are retained when their histogram is bimodal (Ashman's D ≥ 2) and each class covers 10–90 % of the tile; Otsu's method is then applied to the pooled pixels of the (up to 200) most bimodal tiles. Thresholds are computed independently for every image and polarisation, using only pixels inside the analysis domain.

# %%
def in_domain(a, dom=domain):
    b = a.copy(); b[~dom] = np.nan; return b

layers = {"pre_vv": pre_vv, "post_vv": post_vv}
for tag in ("pre_vh", "post_vh", "recession_vv", "recession_vh", "dry_vv", "dry_vh"):
    p = C.DATA_INT / f"s1_{tag}_db.tif"
    if p.exists():
        layers[tag] = None  # loaded lazily
thr, thr_rows = {}, []
for name in layers:
    a = layers[name] if layers[name] is not None else R.read(C.DATA_INT / f"s1_{name}_db.tif")
    dom = st_mask & np.isfinite(a)
    r = F.split_based_otsu(in_domain(a, dom), tile=C.OTSU_TILE_SIZE)
    thr[name] = r.threshold
    thr_rows.append({"layer": name, "threshold_db": round(r.threshold, 2), "tiles_valid": r.n_tiles_total,
                     "tiles_bimodal_used": r.n_tiles_selected,
                     "tile_thr_p10": round(np.percentile(r.tile_thresholds, 10), 2),
                     "tile_thr_p90": round(np.percentile(r.tile_thresholds, 90), 2),
                     "global_otsu_db": round(F.otsu_threshold(a[dom][::5], value_range=(-35, 5)), 2)})
    if layers[name] is None:
        del a
thr_df = pd.DataFrame(thr_rows)
thr_df.to_csv(C.OUT_STATS / "otsu_thresholds.csv", index=False)
thr_df

# %% [markdown]
# The column `global_otsu_db` shows Otsu applied to the whole-scene histogram. Where it differs strongly from the split-based value, the whole-scene histogram is dominated by land and the global threshold is unreliable — the reason for the split-based approach.
#
# ## 2. Testing the water classifier against an independent reference
# Before trusting a threshold for *flood* mapping we test whether it separates *water from land* correctly. The **JRC Global Surface Water** dataset (Landsat 1984–2020, independent of Sentinel-1) provides reference classes:
# * **reference water:** occurrence ≥ 90 %, eroded by 3 pixels (removes mixed shoreline pixels and the 30 m → 10 m resampling edge);
# * **reference land:** occurrence = 0 % *and* not classified as water or wetland by ESA WorldCover 2021, eroded by 3 pixels.
#
# Points are drawn on a 500 m lattice (50-pixel spacing) to reduce spatial autocorrelation, then up to 2,500 per class are randomly selected (seed 42). No parameter was tuned on these samples — thresholds come from the unsupervised Otsu procedure above — so there is no training/validation leakage.
#
# This tests the **classifier**, not the flood map: it says how well each image separates stable water from stable land, which bounds the reliability of the subsequent change detection.

# %%
ref_water = ndimage.binary_erosion(occ >= 90, iterations=3)
ref_land = ndimage.binary_erosion((occ == 0) & (wc != 80) & (wc != 90) & (wc != 95), iterations=3)
lattice = np.zeros(st_mask.shape, bool); lattice[::50, ::50] = True
rng = np.random.default_rng(42)
def sample(mask, n):
    idx = np.flatnonzero(mask & lattice & domain)
    return rng.choice(idx, min(n, idx.size), replace=False)
iw, il = sample(ref_water, 2500), sample(ref_land, 2500)
idx = np.concatenate([iw, il]); ref = np.concatenate([np.ones(iw.size, bool), np.zeros(il.size, bool)])
print(f"reference samples: water {iw.size}, land {il.size}")
val_rows = []
for name in thr:
    a = layers[name] if layers[name] is not None else R.read(C.DATA_INT / f"s1_{name}_db.tif")
    v = a.ravel()[idx]
    ok = np.isfinite(v)
    m = F.confusion_metrics(v[ok] < thr[name], ref[ok])
    val_rows.append({"layer": name, "threshold_db": round(thr[name], 2), **{k: (round(x, 3) if isinstance(x, float) else x) for k, x in m.items()}})
    if layers[name] is None:
        del a
val = pd.DataFrame(val_rows)
val.to_csv(C.OUT_STATS / "water_classifier_validation_jrc.csv", index=False)
val[["layer", "threshold_db", "n", "TP", "FP", "FN", "TN", "overall_accuracy", "precision", "recall", "f1", "iou", "kappa"]]

# %% [markdown]
# ## 3. Defining reference water: diagnosis of a first iteration
# The first version of the workflow excluded only JRC occurrence ≥ 80 %. Inspecting its output showed that a large part of the "new water" lay on lagoon surfaces. Those pixels had a pre-event VV of about −9 dB (far too bright for calm open water; consistent with wind roughening or floating vegetation such as water hyacinth, common on Lagos Lagoon in the rainy season) and became dark on 30 June. Most were still dark on 12 July. They are changes in the *state of an existing water surface*, not new inundation. JRC records such areas as intermittent water (occurrence < 80 %) precisely because they are often hidden. The table reproduces that diagnosis. The mask was then extended with ESA WorldCover 2021 class 80. This decision was based on the physical signature only; no reference flood data were used, so it introduces no validation leakage.

# %%
rec = R.read(C.DATA_INT / "s1_recession_vv_db.tif")
water_rec = F.classify_water(rec, thr["recession_vv"])
del rec; gc.collect()
it1 = F.detect_flood(pre_vv, post_vv, water_threshold_db=thr["post_vv"], pre_threshold_db=thr["pre_vv"],
                     change_threshold_db=C.CHANGE_THRESHOLD_DB, permanent_water=perm_jrc, slope_deg=slope,
                     slope_max=C.SLOPE_MAX_DEG, min_patch_pixels=C.MIN_PATCH_PIXELS, valid=domain)["flood"]
WCN = {10: "Tree cover", 20: "Shrubland", 30: "Grassland", 40: "Cropland", 50: "Built-up", 60: "Bare / sparse",
       80: "Permanent water bodies", 90: "Herbaceous wetland", 95: "Mangroves"}
diag = pd.DataFrame({"worldcover": pd.Series(wc[it1]).map(WCN), "pre_vv_db": pre_vv[it1], "post_vv_db": post_vv[it1],
                     "still_water_12jul": water_rec[it1]})
diag_t = diag.groupby("worldcover").agg(km2=("pre_vv_db", lambda v: v.size * RES * RES / 1e6),
                                         median_pre_vv_db=("pre_vv_db", "median"), median_post_vv_db=("post_vv_db", "median"),
                                         share_still_water_12jul=("still_water_12jul", "mean")).sort_values("km2", ascending=False)
diag_t.round(2).to_csv(C.OUT_STATS / "iteration1_diagnosis_jrc_only_mask.csv")
print(f"Iteration 1 (JRC-only mask): {km2(it1):.2f} km2")
del diag, it1; gc.collect()
diag_t.round(2)

# %% [markdown]
# ## 4. Primary flood map (VV, split-based Otsu, ΔVV < −3 dB, revised reference-water mask)

# %%
res = F.detect_flood(pre_vv, post_vv, water_threshold_db=thr["post_vv"], pre_threshold_db=thr["pre_vv"],
                     change_threshold_db=C.CHANGE_THRESHOLD_DB, permanent_water=perm, slope_deg=slope,
                     slope_max=C.SLOPE_MAX_DEG, min_patch_pixels=C.MIN_PATCH_PIXELS, valid=domain)
flood = res["flood"]
steps = pd.DataFrame([
    {"step": "open water post-event (VV < T_post)", "km2": km2(res["water_post"] & domain)},
    {"step": "open water pre-event (VV < T_pre)", "km2": km2(res["water_pre"] & domain)},
    {"step": "candidates: water post & not water pre & dVV < -3 dB", "km2": km2(res["candidate"])},
    {"step": "removed: reference water (JRC >= 80% or WorldCover water)", "km2": -km2(res["excluded_permanent"])},
    {"step": "removed: slope > 5 deg", "km2": -km2(res["excluded_slope"])},
    {"step": "removed: patches < 8 px (800 m2)", "km2": -km2(res["excluded_small"])},
    {"step": "FINAL mapped new inundation", "km2": km2(flood)},
])
steps["km2"] = steps["km2"].round(2)
steps.to_csv(C.OUT_STATS / "flood_extraction_steps.csv", index=False)
n_patches = ndimage.label(flood, structure=np.ones((3, 3)))[1]
print(f"Mapped inundation: {km2(flood):.2f} km2 = {km2(flood) / analysed_km2:.2%} of the analysed area "
      f"({km2(flood) / (analysed_km2 - km2(domain & perm)):.2%} of analysed land); {n_patches:,} patches")
steps

# %%
R.write(np.where(domain, flood, 255).astype("uint8"), C.DATA_PROC / "flood_extent_20260630.tif", gb, nodata=255,
        description="1 = newly inundated at 30 Jun 2026 05:29 UTC overpass, 0 = not detected, 255 = outside analysis domain",
        method=f"VV change detection; T_post={thr['post_vv']:.2f} dB, T_pre={thr['pre_vv']:.2f} dB, dVV<{C.CHANGE_THRESHOLD_DB} dB, "
               f"reference water excluded (JRC GSW v1.3 occ>={C.JRC_PERMANENT_OCCURRENCE} or WorldCover 2021 class 80), slope<={C.SLOPE_MAX_DEG}, MMU {C.MIN_PATCH_PIXELS}px")
R.write(np.where(domain, res["water_post"], 255).astype("uint8"), C.DATA_PROC / "water_post_20260630.tif", gb, nodata=255)
R.write(np.where(domain, res["water_pre"], 255).astype("uint8"), C.DATA_PROC / "water_pre_20260618.tif", gb, nodata=255)
R.write(np.where(st_mask, domain, 0).astype("uint8"), C.DATA_PROC / "analysis_domain.tif", gb, nodata=None)
polys = E.mask_to_polygons(flood, gb.affine, C.CRS_PROC)
polys["area_m2"] = polys["area_m2"].round(1)
polys = polys.to_crs(C.CRS_GEO)
polys.to_file(C.DATA_PROC / "flood_extent_20260630.gpkg", layer="flood_extent", driver="GPKG")
print(f"{len(polys):,} flood polygons written; total polygon area {polys.area_m2.sum() / 1e6:.2f} km2 (LAEA)")

# %% [markdown]
# ## 5. VH-based alternative and polarisation agreement

# %%
pre_vh = R.read(C.DATA_INT / "s1_pre_vh_db.tif"); post_vh = R.read(C.DATA_INT / "s1_post_vh_db.tif")
res_vh = F.detect_flood(pre_vh, post_vh, water_threshold_db=thr["post_vh"], pre_threshold_db=thr["pre_vh"],
                        change_threshold_db=C.CHANGE_THRESHOLD_DB, permanent_water=perm, slope_deg=slope,
                        slope_max=C.SLOPE_MAX_DEG, min_patch_pixels=C.MIN_PATCH_PIXELS, valid=domain)
flood_vh = res_vh["flood"]
both = flood & flood_vh; either = flood | flood_vh
pol = {"VV map km2": km2(flood), "VH map km2": km2(flood_vh), "both km2": km2(both), "either km2": km2(either),
       "Jaccard (IoU) VV vs VH": both.sum() / either.sum(), "share of VV map confirmed by VH": both.sum() / flood.sum()}
pd.Series(pol).round(3).to_csv(C.OUT_STATS / "polarisation_agreement.csv")
R.write(np.where(domain, both, 255).astype("uint8"), C.DATA_PROC / "flood_extent_high_confidence_vv_vh.tif", gb, nodata=255,
        description="1 = mapped by both VV and VH change detection")
del pre_vh, post_vh, res_vh; gc.collect()
pd.Series(pol).round(3)

# %% [markdown]
# ## 6. Sensitivity analysis
# ### 5a. Water threshold × change threshold
# Offsets of −1 … +1 dB are added to both Otsu thresholds and the change threshold is varied from −2 to −5 dB (20 combinations). Each pixel's **detection frequency** (number of the 20 configurations in which it is mapped) is stored as a confidence layer.

# %%
grid_rows = []
freq = np.zeros(st_mask.shape, dtype="uint8")
for off in C.THRESHOLD_SENSITIVITY_DB:
    for chg in C.CHANGE_SENSITIVITY_DB:
        r = F.detect_flood(pre_vv, post_vv, water_threshold_db=thr["post_vv"] + off, pre_threshold_db=thr["pre_vv"] + off,
                           change_threshold_db=chg, permanent_water=perm, slope_deg=slope, slope_max=C.SLOPE_MAX_DEG,
                           min_patch_pixels=C.MIN_PATCH_PIXELS, valid=domain)
        freq += r["flood"].astype("uint8")
        grid_rows.append({"water_thr_offset_db": off, "change_thr_db": chg, "km2": km2(r["flood"])})
        del r
grid = pd.DataFrame(grid_rows)
grid.to_csv(C.OUT_STATS / "sensitivity_thresholds.csv", index=False)
R.write(np.where(domain, freq, 255).astype("uint8"), C.DATA_PROC / "flood_detection_frequency.tif", gb, nodata=255,
        description="number of 20 threshold configurations in which the pixel is mapped as inundated")
piv = grid.pivot(index="water_thr_offset_db", columns="change_thr_db", values="km2")
fig, ax = plt.subplots(figsize=(6.2, 4))
im = ax.imshow(piv.values, cmap="YlOrRd", aspect="auto")
ax.set_xticks(range(piv.shape[1])); ax.set_xticklabels([f"{c:g}" for c in piv.columns])
ax.set_yticks(range(piv.shape[0])); ax.set_yticklabels([f"{o:+g}" for o in piv.index])
for i in range(piv.shape[0]):
    for j in range(piv.shape[1]):
        ax.text(j, i, f"{piv.values[i, j]:.1f}", ha="center", va="center", fontsize=8,
                color="white" if piv.values[i, j] > piv.values.mean() else "black")
ax.set_xlabel("change threshold ΔVV (dB)"); ax.set_ylabel("offset added to Otsu water thresholds (dB)")
ax.set_title("Mapped inundation (km²) under alternative thresholds", fontsize=10)
plt.colorbar(im, ax=ax, label="km²"); fig.tight_layout()
fig.savefig(C.OUT_FIGS / "sensitivity_threshold_grid.png", dpi=250); plt.show()
stable = freq >= 15
print(f"Range across 20 configurations: {grid.km2.min():.2f} - {grid.km2.max():.2f} km2 (primary: {km2(flood):.2f} km2). "
      f"Pixels mapped in >= 15/20 configurations: {km2(stable):.2f} km2; in all 20: {km2(freq == 20):.2f} km2")

# %% [markdown]
# ### 5b. One-at-a-time sensitivity to other processing choices

# %%
base = dict(water_threshold_db=thr["post_vv"], pre_threshold_db=thr["pre_vv"], change_threshold_db=C.CHANGE_THRESHOLD_DB,
            permanent_water=perm, slope_deg=slope, slope_max=C.SLOPE_MAX_DEG, min_patch_pixels=C.MIN_PATCH_PIXELS, valid=domain)
oat = [{"factor": "primary configuration", "setting": "as above", "km2": km2(flood)}]
def run(label, setting, pre=None, post=None, save_as=None, **kw):
    """Re-run the detection with one factor changed and compare it with the primary map.

    Overlap metrics (pixel counts): jaccard = |A n P| / |A u P|; share_of_alt_in_primary = |A n P| / |A|;
    share_of_primary_in_alt = |A n P| / |P|  (A = alternative map, P = primary map)."""
    args = dict(base); args.update(kw)
    r = F.detect_flood(pre if pre is not None else pre_vv, post if post is not None else post_vv, **args)
    a = r["flood"]; inter = (a & flood).sum()
    oat.append({"factor": label, "setting": setting, "km2": km2(a),
                "jaccard_with_primary": inter / max((a | flood).sum(), 1),
                "share_of_alt_in_primary": inter / max(a.sum(), 1),
                "share_of_primary_in_alt": inter / max(flood.sum(), 1)})
    if save_as:
        R.write(np.where(domain, a, 255).astype("uint8"), C.DATA_PROC / save_as, gb, nodata=255,
                description=f"sensitivity variant: {label}, {setting}")
    del r
for mmu in (1, 25, 100):
    run("minimum mapping unit", f"{mmu} px ({mmu * 100} m2)", min_patch_pixels=mmu)
for s_ in (2.0, 10.0):
    run("slope mask", f"<= {s_} deg", slope_max=s_)
run("slope mask", "none", slope_deg=None)
for o_ in (50, 95):
    run("reference-water definition", f"JRC occurrence >= {o_}% or WorldCover water", permanent_water=F.reference_water(occ, wc, o_))
run("reference-water definition", "JRC occurrence >= 80% only (iteration 1)", permanent_water=perm_jrc)
run("reference-water definition", "none", permanent_water=None)
run("water threshold", "single common threshold (post Otsu applied to both dates)", pre_threshold_db=thr["post_vv"])
# Speckle filter: no filter (raw gamma0)
raw_pre = P.lin_to_db(R.read(C.DATA_INT / "s1_pre_vv.tif")); raw_post = P.lin_to_db(R.read(C.DATA_INT / "s1_post_vv.tif"))
t_raw_post = F.split_based_otsu(in_domain(raw_post), tile=C.OTSU_TILE_SIZE).threshold
t_raw_pre = F.split_based_otsu(in_domain(raw_pre), tile=C.OTSU_TILE_SIZE).threshold
run("speckle filter", f"none (raw; T_post={t_raw_post:.1f}, T_pre={t_raw_pre:.1f} dB)", pre=raw_pre, post=raw_post,
    water_threshold_db=t_raw_post, pre_threshold_db=t_raw_pre)
del raw_pre, raw_post; gc.collect()
# Pre-event baseline: dry-season median and the 23 June Sentinel-1A acquisition
if (C.DATA_INT / "s1_dry_vv_db.tif").exists():
    dry = R.read(C.DATA_INT / "s1_dry_vv_db.tif")
    run("pre-event baseline", f"dry-season median Dec 2025-Feb 2026 (T={thr['dry_vv']:.1f} dB)", pre=dry, pre_threshold_db=thr["dry_vv"],
        valid=domain & np.isfinite(dry), save_as="flood_variant_baseline_dry_median.tif")
    del dry
if (C.DATA_INT / "s1_prealt_vv_db.tif").exists():
    alt = R.read(C.DATA_INT / "s1_prealt_vv_db.tif")
    t_alt = F.split_based_otsu(in_domain(alt, st_mask & np.isfinite(alt)), tile=C.OTSU_TILE_SIZE).threshold
    run("pre-event baseline", f"23 June 2026 Sentinel-1A (T={t_alt:.1f} dB)", pre=alt, pre_threshold_db=t_alt,
        valid=domain & np.isfinite(alt), save_as="flood_variant_baseline_20260623.tif")
    del alt
gc.collect()
oat = pd.DataFrame(oat)
oat["change_vs_primary_pct"] = 100 * (oat["km2"] / km2(flood) - 1)
oat.round(3).to_csv(C.OUT_STATS / "sensitivity_one_at_a_time.csv", index=False)
oat.round(3)

# %% [markdown]
# ## 7. Temporal consistency and attribution of the mapped inundation
# If the mapped pixels are genuine flood water from the 28 June–1 July event, many should have drained 12 days later. Pixels still dark on 12 July are persistent seasonal inundation (wetlands, lagoon-fringe floodplains), standing water, or look-alikes. Each mapped pixel is also attributed by historical water frequency (JRC occurrence = 0: land never observed as water in 1984–2020; > 0: seasonal/intermittent water area).

# %%
rec = R.read(C.DATA_INT / "s1_recession_vv_db.tif")
rec_valid = flood & np.isfinite(rec)
still = (water_rec & rec_valid).sum() / max(rec_valid.sum(), 1)
recov = (rec - pre_vv)[rec_valid]
print(f"Of the mapped inundation, {still:.1%} is still classified as open water on 12 July 2026; "
      f"{1 - still:.1%} has returned above the water threshold.")
print(f"Median VV change 12 Jul vs 18 Jun inside mapped inundation: {np.nanmedian(recov):+.2f} dB "
      f"(30 Jun vs 18 Jun: {np.nanmedian((post_vv - pre_vv)[flood]):+.2f} dB)")
R.write(np.where(domain, (flood & water_rec).astype("uint8") + flood.astype("uint8"), 255).astype("uint8"),
        C.DATA_PROC / "flood_persistence_20260712.tif", gb, nodata=255,
        description="0 not flooded 30 Jun; 1 flooded 30 Jun, drained by 12 Jul; 2 flooded 30 Jun, still water 12 Jul")
cls = F.attribute_inundation(flood, occ, water_rec)
R.write(np.where(domain, cls, 255).astype("uint8"), C.DATA_PROC / "flood_attribution.tif", gb, nodata=255,
        description="1 never-water land, drained by 12 Jul; 2 never-water land, still water 12 Jul; 3 seasonal water area, drained; 4 seasonal water area, still water")
CLS = {1: "never-water land, drained by 12 Jul", 2: "never-water land, still water 12 Jul",
       3: "seasonal-water area, drained by 12 Jul", 4: "seasonal-water area, still water 12 Jul"}
attr = pd.DataFrame([{"class": CLS[k], "km2": km2(cls == k)} for k in CLS])
attr["share"] = attr.km2 / attr.km2.sum()
attr.round(3).to_csv(C.OUT_STATS / "flood_attribution.csv", index=False)
display(attr.round(3))
persist = {"share_still_water_12jul": still, "median_dVV_12jul_vs_pre": float(np.nanmedian(recov)),
           "km2_never_water_land": km2((cls == 1) | (cls == 2)),
           "km2_transient": km2((cls == 1) | (cls == 3))}
json.dump(persist, open(C.OUT_STATS / "recession_consistency.json", "w"), indent=2)
del rec, recov; gc.collect()

# %% [markdown]
# ## 8. Inundated area by LGA and by pre-event land cover

# %%
zone = R.rasterize_polygons(lgas, gb, values=list(range(1, len(lgas) + 1)), dtype="uint8")
by_lga = E.summarise_by_zone(lgas, "shapeName", zone, flood, domain, RES, area_corr)
zone_id = {n: i + 1 for i, n in enumerate(lgas.shapeName)}
by_lga["stable_km2_15of20"] = [km2(stable & (zone == zone_id[n])) for n in by_lga.shapeName]
by_lga = by_lga.rename(columns={"shapeName": "LGA"})
by_lga.round(3).to_csv(C.OUT_STATS / "inundation_by_lga.csv", index=False)
by_lga.round(3)

# %%
WC = {10: "Tree cover", 20: "Shrubland", 30: "Grassland", 40: "Cropland", 50: "Built-up", 60: "Bare / sparse",
      80: "Permanent water bodies", 90: "Herbaceous wetland", 95: "Mangroves"}
rows = []
for code, name in WC.items():
    m = domain & (wc == code)
    rows.append({"worldcover_2021": name, "class_area_km2": km2(m), "inundated_km2": km2(m & flood)})
lc = pd.DataFrame(rows)
lc["share_of_inundation"] = lc["inundated_km2"] / km2(flood)
lc["inundated_share_of_class"] = lc["inundated_km2"] / lc["class_area_km2"]
lc.round(4).to_csv(C.OUT_STATS / "inundation_by_landcover.csv", index=False)
lc.round(3)

# %% [markdown]
# ## 9. Map 05 – Extracted flood inundation extent

# %%
FD = 5
def block_mean(a, f=FD):
    h, w = (a.shape[0] // f) * f, (a.shape[1] // f) * f
    return a[:h, :w].reshape(h // f, f, w // f, f).mean(axis=(1, 3))
h_, w_ = (st_mask.shape[0] // FD) * FD, (st_mask.shape[1] // FD) * FD
ext_d = (gb.affine.c, gb.affine.c + w_ * RES, gb.affine.f - h_ * RES, gb.affine.f)
b = st.total_bounds; bounds = (b[0] - 1500, b[1] - 1500, b[2] + 1500, b[3] + 1500)
ffrac = block_mean(flood.astype("float32"))
fig, ax = V.map_frame(bounds, "Map 05 · New open surface water detected by Sentinel-1, 30 June 2026 (06:29 WAT)",
                      f"New open water by VV change detection (Otsu thresholds, ΔVV < {C.CHANGE_THRESHOLD_DB:g} dB); reference water and slopes > {C.SLOPE_MAX_DEG:g}° excluded. "
                      f"Total mapped: {km2(flood):.1f} km²")
ax.imshow(np.where(block_mean(st_mask.astype('float32')) > 0, 1, 0), extent=ext_d, cmap=V.binary_cmap("#f4f1ea"), interpolation="nearest", zorder=0)
ax.imshow(block_mean((wc == 50).astype("float32")) > 0.5, extent=ext_d, cmap=V.binary_cmap("#d2ccc2"), interpolation="nearest", zorder=1)
ax.imshow(block_mean(perm.astype("float32")) > 0.5, extent=ext_d, cmap=V.binary_cmap("#9ecae1"), interpolation="nearest", zorder=2)
ax.imshow(np.where(block_mean((st_mask & ~domain).astype("float32")) > 0.5, 1, 0), extent=ext_d,
          cmap=V.binary_cmap("#e0e0e0"), interpolation="nearest", zorder=2)
fcm = plt.matplotlib.colors.LinearSegmentedColormap.from_list("f", [(0.91, 0.25, 0.17, 0.0), (0.91, 0.25, 0.17, 1.0), (0.55, 0.0, 0.0, 1.0)])
ax.imshow(np.where(ffrac > 0, ffrac, np.nan), extent=ext_d, cmap=fcm, vmin=0, vmax=1, interpolation="nearest", zorder=3)
V.fade_outside(ax, st, bounds, alpha=0.85)
lg.boundary.plot(ax=ax, color="#555", lw=0.45, zorder=5); st.boundary.plot(ax=ax, color="black", lw=1.0, zorder=6)
for _, r in lg.iterrows():
    if r.geometry.area > 150e6:
        p_ = r.geometry.representative_point(); ax.text(p_.x, p_.y, r.shapeName, fontsize=6.5, ha="center", zorder=7, color="#333")
handles = [V.patch("#e8412c", "Mapped new inundation (colour intensity = share of each 50 m display cell inundated at 10 m)"),
           V.patch("#9ecae1", "Reference water (JRC ≥ 80 % or WorldCover water; excluded)"), V.patch("#d2ccc2", "Built-up (WorldCover 2021)"),
           V.patch("#e0e0e0", "No SAR coverage"), plt.Line2D([], [], color="black", lw=1, label="State / LGA boundaries")]
V.finish_map(fig, ax, "Copernicus Sentinel-1D RTC γ⁰ (ESA; Microsoft Planetary Computer); JRC GSW v1.3 (1984–2020); Copernicus DEM GLO-30; ESA WorldCover 2021; geoBoundaries (GRID3). "
             "Analysis at 10 m; displayed at 50 m.", legend_handles=handles, ncol=2)
V.save(fig, "map05_flood_extent")

# %% [markdown]
# ### Map 05b – Detail views at full 10 m resolution
# The three 6 × 6 km windows with the largest mapped inundation are selected automatically (no manual choice of "interesting" areas).

# %%
W = 600
dens = ndimage.uniform_filter(flood.astype("float32"), W)
dens[~domain] = 0
centres = []
d2 = dens.copy()
for _ in range(3):
    r_, c_ = np.unravel_index(np.argmax(d2), d2.shape)
    centres.append((r_, c_))
    d2[max(r_ - W, 0):r_ + W, max(c_ - W, 0):c_ + W] = 0
del dens, d2
fig, axes = plt.subplots(1, 3, figsize=(13, 5.2))
fig.subplots_adjust(left=0.02, right=0.98, top=0.83, bottom=0.17, wspace=0.06)
from pyproj import Transformer
to_geo = Transformer.from_crs(C.CRS_PROC, "EPSG:4326", always_xy=True)
detail_rows = []
for k, (ax, (r_, c_)) in enumerate(zip(axes, centres)):
    r0, c0 = max(r_ - W // 2, 0), max(c_ - W // 2, 0)
    sl = (slice(r0, r0 + W), slice(c0, c0 + W))
    x0 = gb.affine.c + c0 * RES; y1 = gb.affine.f - r0 * RES
    e_ = (x0, x0 + W * RES, y1 - W * RES, y1)
    ax.imshow(post_vv[sl], cmap="gray", vmin=-25, vmax=0, extent=e_, interpolation="nearest")
    ax.imshow(perm[sl], cmap=V.binary_cmap("#3182bd"), extent=e_, interpolation="nearest", alpha=0.55)
    ax.imshow(flood[sl], cmap=V.binary_cmap("#ff2a00"), extent=e_, interpolation="nearest", alpha=0.75)
    lon, lat = to_geo.transform(x0 + W * RES / 2, y1 - W * RES / 2)
    lga_name = lgas.shapeName.iloc[zone[r_, c_] - 1] if zone[r_, c_] > 0 else "-"
    detail_rows.append({"panel": "abc"[k], "LGA": lga_name, "lon": round(lon, 4), "lat": round(lat, 4),
                        "inundated_km2_in_window": E.mask_area_km2(flood[sl], RES, area_corr[sl])})
    ax.set_title(f"({'abc'[k]}) {lga_name} — {lat:.3f}°N, {lon:.3f}°E", fontsize=9)
    ax.set_xticks([]); ax.set_yticks([])
    V.add_scalebar(ax); V.add_north_arrow(ax, x=0.93, y=0.78, size=0.12)
fig.suptitle("Map 05b · Detail of detected new open water (red) on the 30 June 2026 VV image, 10 m pixels", x=0.02, ha="left", fontsize=12, fontweight="bold")
fig.text(0.02, 0.88, "Background: post-event VV γ⁰ (dark = smooth/open water). Blue: reference water (excluded). Windows: 6 × 6 km, chosen automatically as the three densest inundation clusters.",
         fontsize=8.5, color="#444")
fig.legend(handles=[V.patch("#ff2a00", "Mapped new inundation"), V.patch("#3182bd", "Reference water (excluded)")],
           loc="lower left", bbox_to_anchor=(0.02, 0.07), ncol=2, frameon=False, fontsize=8)
V.add_footer(fig, "Copernicus Sentinel-1D RTC γ⁰ (ESA; Microsoft Planetary Computer); JRC GSW v1.3 (1984–2020).")
V.save(fig, "map05b_flood_detail")
pd.DataFrame(detail_rows).to_csv(C.OUT_STATS / "detail_windows.csv", index=False)
pd.DataFrame(detail_rows)

# %% [markdown]
# ## 10. Detection-frequency (confidence) map

# %%
fq = block_mean(np.where(domain, freq, 0).astype("float32"))
fig, ax = V.map_frame(bounds, "Figure · Flood detection frequency across 20 threshold configurations",
                      "Mean number of configurations (water-threshold offset −1…+1 dB × change threshold −2…−5 dB) that map each 10 m pixel as inundated, averaged per 50 m cell")
ax.imshow(np.where(block_mean(st_mask.astype('float32')) > 0, 1, 0), extent=ext_d, cmap=V.binary_cmap("#f4f1ea"), interpolation="nearest")
ax.imshow(block_mean(perm.astype("float32")) > 0.5, extent=ext_d, cmap=V.binary_cmap("#9ecae1"), interpolation="nearest")
im = ax.imshow(np.where(fq > 0.5, fq, np.nan), extent=ext_d, cmap="magma_r", vmin=0, vmax=20, interpolation="nearest")
V.fade_outside(ax, st, bounds, alpha=0.85); st.boundary.plot(ax=ax, color="black", lw=1)
cax = ax.inset_axes([0.73, 0.94, 0.18, 0.025]); cb = fig.colorbar(im, cax=cax, orientation="horizontal")
cb.set_label("configurations (of 20)", fontsize=7); cb.ax.tick_params(labelsize=6)
V.finish_map(fig, ax, "Copernicus Sentinel-1D RTC (ESA; Microsoft Planetary Computer); JRC GSW v1.3 (1984–2020); geoBoundaries.",
             legend_handles=[V.patch("#9ecae1", "Permanent water")])
V.save(fig, "fig_detection_frequency", outdir=C.OUT_FIGS)

# %%
summary = {"analysed_area_km2": analysed_km2, "state_area_share_analysed": float(domain.sum() / st_mask.sum()),
           "thresholds_db": thr, "flood_km2_primary": km2(flood), "flood_km2_vh": km2(flood_vh),
           "flood_km2_range_20cfg": [float(grid.km2.min()), float(grid.km2.max())],
           "flood_km2_stable_15of20": km2(stable), "n_patches": int(n_patches), **persist}
json.dump(summary, open(C.OUT_STATS / "flood_summary.json", "w"), indent=2, default=float)
summary
