# %% [markdown]
# # 05 · Validation, uncertainty and final visualisation
#
# ## What can and cannot be validated
# A pixel-level accuracy assessment of a flood map needs an **independent reference of the flood itself at (nearly) the same time**. We searched for one:
#
# * **Sentinel-2 L2A**, 25 June – 8 July 2026: every granule over Lagos had 82–100 % cloud cover.
# * **Landsat 8/9 C2 L2**: Landsat 9 imaged Lagos at 09:56 UTC on 30 June 2026, only 4.5 h after Sentinel-1 — but its QA band flags **0 %** of Lagos State as clear; 29 June also 0 %; 7 July has 6.6 % clear, a week after the documented flood day.
# * **Copernicus EMS Rapid Mapping**: no activation for this event was found (Nigerian activations EMSR314, 2018, and EMSR753, 2024, concern other regions).
#
# Therefore **no flood accuracy metrics (OA, precision, recall, F1, IoU) are reported for the flood map**. Reporting them against a reference we do not have would be fabrication. Instead the evidence below is combined:
#
# 1. accuracy of the **water/land classifier** against an independent optical reference (JRC GSW, notebook 03);
# 2. **sensitivity analysis** of the mapped extent to every processing choice (notebook 03);
# 3. **temporal consistency** with the 12 July recession image and **polarisation consistency** VV vs VH (notebook 03);
# 4. a **report-based plausibility check** against neighbourhoods named as flooded in press reports (below).

# %%
import sys, json, time
from pathlib import Path
sys.path.insert(0, str(Path.cwd().parent))
import numpy as np, pandas as pd, geopandas as gpd, matplotlib.pyplot as plt, requests
from shapely.geometry import Point
from src import config as C, data_acquisition as D, raster_io as R, exposure_analysis as E, visualisation as V
gb = D.get_geobox(); RES = C.RESOLUTION
state = D.get_lagos_state(); lgas = D.get_lagos_lgas()
st = state.to_crs(C.CRS_PROC); lg = lgas.to_crs(C.CRS_PROC)
st_mask = R.rasterize_polygons(state, gb).astype(bool)
domain = R.read(C.DATA_PROC / "analysis_domain.tif") == 1
flood = R.read(C.DATA_PROC / "flood_extent_20260630.tif") == 1
freq = R.read(C.DATA_PROC / "flood_detection_frequency.tif")
occ = R.read(C.DATA_INT / "jrc_gsw_occurrence.tif").astype("int16"); occ = np.where(occ > 100, 0, occ)
wc = R.read(C.DATA_INT / "esa_worldcover_2021.tif")
from src import flood_detection as F
perm = F.reference_water(occ, wc, C.JRC_PERMANENT_OCCURRENCE)  # JRC >= 80 % or WorldCover water
land = domain & ~perm
summ = json.load(open(C.OUT_STATS / "flood_summary.json"))
expo = json.load(open(C.OUT_STATS / "exposure_summary.json"))

# %% [markdown]
# ## 1. Water-classifier accuracy against JRC Global Surface Water

# %%
val = pd.read_csv(C.OUT_STATS / "water_classifier_validation_jrc.csv")
val[["layer", "threshold_db", "n", "overall_accuracy", "precision", "recall", "f1", "iou", "kappa"]].round(3)

# %% [markdown]
# ## 2. Report-based plausibility check
# Neighbourhoods named as flooded in three press reports dated 1 July 2026 (Vanguard and Premium Times, via AllAfrica; "Lekki" in the reports is geocoded as Lekki Phase 1) are geocoded with OpenStreetMap Nominatim (cached in `data/reference/reported_flood_locations.csv`). For each we compute the share of analysed land mapped as new open water within 1 km and 2 km, and the share of built-up land.
#
# Limitations of this check: a neighbourhood name geocodes to a single point although reports describe flooding at street level somewhere in that neighbourhood; reports are biased towards places where journalists and road users are; and absence of mapped inundation does **not** contradict a report, because C-band SAR is known from the literature to have limited sensitivity to street-level flooding in dense built-up areas. The check therefore tests *consistency*, not accuracy.

# %%
REPORTED = ["Victoria Island", "Lekki Phase 1", "Ikoyi", "Ikeja", "Gbagada", "Oworonsoki", "Maryland", "Mushin", "Mafoluku",
            "Ikorodu", "Ajah", "Agungi", "Ikota", "Isashi", "Ojo", "Okokomaiko", "Yaba", "Oyingbo", "Okota", "Agege",
            "Ojota", "Iwaya", "Ajiran"]
ref_dir = C.ROOT / "data" / "reference"; ref_dir.mkdir(exist_ok=True)
cache = ref_dir / "reported_flood_locations.csv"
known = pd.read_csv(cache) if cache.exists() else pd.DataFrame(columns=["name", "lon", "lat", "display_name"])
rows = known.to_dict("records")
for nm in REPORTED:
    if nm in set(known["name"]):
        continue
    r = requests.get("https://nominatim.openstreetmap.org/search",
                     params={"q": f"{nm}, Lagos, Nigeria", "format": "json", "limit": 1},
                     headers={"User-Agent": "lagos-s1-flood-research/1.0 (academic, non-commercial)"}, timeout=30)
    js = r.json()
    rows.append({"name": nm, "lon": float(js[0]["lon"]) if js else np.nan, "lat": float(js[0]["lat"]) if js else np.nan,
                 "display_name": js[0]["display_name"] if js else "NOT FOUND"})
    time.sleep(1.1)  # Nominatim usage policy: max 1 request per second
locs = pd.DataFrame(rows); locs.to_csv(cache, index=False)
locs = locs.dropna(subset=["lon"])
g = gpd.GeoDataFrame(locs, geometry=gpd.points_from_xy(locs.lon, locs.lat), crs=C.CRS_GEO).to_crs(C.CRS_PROC)
g = g[g.within(st.geometry.iloc[0])].reset_index(drop=True)
inv = ~gb.affine
rows = []
yy, xx = np.ogrid[-200:201, -200:201]
for _, r in g.iterrows():
    c, rr = inv * (r.geometry.x, r.geometry.y); c, rr = int(c), int(rr)
    rec = {"location": r["name"]}
    for rad in (1000, 2000):
        k = rad // RES
        disk = (yy[200 - k:200 + k + 1] ** 2 + xx[:, 200 - k:200 + k + 1] ** 2) <= k * k
        sl = (slice(rr - k, rr + k + 1), slice(c - k, c + k + 1))
        L = land[sl] & disk; Fm = flood[sl] & disk
        rec[f"analysed_land_{rad//1000}km_km2"] = L.sum() * RES * RES / 1e6
        rec[f"inundated_share_{rad//1000}km"] = Fm.sum() / L.sum() if L.sum() else np.nan
        if rad == 1000:
            rec["builtup_share_1km"] = ((wc[sl] == 50) & disk & domain[sl]).sum() / max((disk & domain[sl]).sum(), 1)
    rows.append(rec)
plaus = pd.DataFrame(rows)
base_share = flood.sum() / land.sum()
plaus["ratio_to_state_mean_2km"] = plaus["inundated_share_2km"] / base_share
plaus = plaus.sort_values("inundated_share_2km", ascending=False)
plaus.round(4).to_csv(C.OUT_STATS / "plausibility_reported_locations.csv", index=False)
print(f"State-wide share of analysed land mapped as new open water: {base_share:.3%}")
print(f"Reported locations with any mapped inundation within 2 km: {(plaus.inundated_share_2km > 0).sum()} of {len(plaus)}; "
      f"above the state mean: {(plaus.ratio_to_state_mean_2km > 1).sum()}")
plaus.round(4)

# %%
fig, ax = plt.subplots(figsize=(10, 4))
x = np.arange(len(plaus))
sc = ax.bar(x, 100 * plaus["inundated_share_2km"], color=plt.cm.copper_r(plaus["builtup_share_1km"]))
ax.axhline(100 * base_share, color="k", ls="--", lw=1, label=f"state mean ({100*base_share:.2f} %)")
ax.set_xticks(x); ax.set_xticklabels(plaus.location, rotation=60, ha="right", fontsize=8)
ax.set_ylabel("% of analysed land mapped as\nnew open water within 2 km"); ax.legend(fontsize=8)
sm = plt.cm.ScalarMappable(cmap="copper_r", norm=plt.Normalize(0, 1)); cb = plt.colorbar(sm, ax=ax, pad=0.01)
cb.set_label("built-up share within 1 km", fontsize=8)
ax.set_title("Detected new open water around locations named as flooded in press reports of 1 July 2026", fontsize=10, loc="left")
fig.tight_layout(); fig.savefig(C.OUT_FIGS / "plausibility_reported_locations.png", dpi=250); plt.show()

# %% [markdown]
# ### 2b. Backscatter change in built-up land: an observation, not a proof
# The plausibility check shows almost no mapped water near the reported urban locations. One possible explanation is the known behaviour of C-band SAR in dense built-up areas (layover, shadow, double bounce; Mason et al., 2010); others are that street water had drained or was too shallow or narrow by 06:29 WAT, that rain roughened the water surface, or that some reported locations were not flooded at the overpass time. The diagnostic below compares ΔVV in built-up pixels (WorldCover class 50) within 1 km of the reported locations with built-up pixels elsewhere. If the radar had registered urban flooding as darkening, the reported neighbourhoods should show more negative ΔVV than the rest of the city. This test **cannot distinguish between the explanations above**; it only records what the radar saw.

# %%
chg = R.read(C.DATA_INT / "s1_change_vv_db.tif")
near = np.zeros(st_mask.shape, bool)
k = 1000 // RES; yy1, xx1 = np.ogrid[-k:k + 1, -k:k + 1]; disk1 = yy1 ** 2 + xx1 ** 2 <= k * k
for p_ in g.geometry:
    c, rr = inv * (p_.x, p_.y); c, rr = int(c), int(rr)
    if k <= rr < st_mask.shape[0] - k and k <= c < st_mask.shape[1] - k:
        near[rr - k:rr + k + 1, c - k:c + k + 1] |= disk1
bu = (wc == 50) & domain & np.isfinite(chg)
rows_ = []
for lab, m in [("built-up within 1 km of reported locations", bu & near), ("built-up elsewhere in analysis domain", bu & ~near),
               ("non-built, non-water land", domain & (wc != 50) & (wc != 80) & np.isfinite(chg))]:
    v = chg[m]
    rows_.append({"group": lab, "pixels": int(v.size), "median_dVV_db": float(np.median(v)),
                  "share_dVV_below_-3db": float(np.mean(v < -3)), "share_dVV_above_+3db": float(np.mean(v > 3))})
bu_diag = pd.DataFrame(rows_)
post_db = R.read(C.DATA_INT / "s1_post_vv_db.tif")
bu_diag.attrs["share_builtup_dark_post"] = float(np.mean(post_db[bu] < summ["thresholds_db"]["post_vv"]))
del post_db, chg
bu_diag.round(4).to_csv(C.OUT_STATS / "builtup_backscatter_change_diagnostic.csv", index=False)
print(f"share of built-up pixels below the post-event water threshold: {bu_diag.attrs['share_builtup_dark_post']:.4f}")
bu_diag.round(3)

# %% [markdown]
# ## 3. Sensitivity summary (one-at-a-time)

# %%
oat = pd.read_csv(C.OUT_STATS / "sensitivity_one_at_a_time.csv")
o = oat[oat.factor != "primary configuration"].copy()
o["label"] = o.factor + ": " + o.setting.str.slice(0, 60)
o = o.sort_values("change_vs_primary_pct")
fig, ax = plt.subplots(figsize=(10, 0.32 * len(o) + 1.2))
ax.barh(o.label, o.change_vs_primary_pct, color=np.where(o.change_vs_primary_pct < 0, "#2b8cbe", "#e8412c"))
ax.axvline(0, color="k", lw=0.8)
ax.set_xlabel(f"change in mapped new open water area vs primary configuration (%)  [primary = {summ['flood_km2_primary']:.1f} km²]")
ax.tick_params(axis="y", labelsize=7.5)
ax.set_title("One-at-a-time sensitivity of the mapped new open water", fontsize=10, loc="left")
fig.tight_layout(); fig.savefig(C.OUT_FIGS / "sensitivity_one_at_a_time.png", dpi=250); plt.show()
grid = pd.read_csv(C.OUT_STATS / "sensitivity_thresholds.csv")
print(f"Threshold grid (20 configurations): {grid.km2.min():.1f} – {grid.km2.max():.1f} km²; "
      f"stable core (≥15/20): {summ['flood_km2_stable_15of20']:.1f} km²")

# %% [markdown]
# ## 4. Optical context of the densest mapped clusters
# The three 6 × 6 km windows of Map 05b are shown next to the least-cloudy Sentinel-2 L2A true-colour image from the preceding dry seasons (November 2024 – March 2026). These images are **not** contemporaneous with the flood, so they cannot validate it. They show what kind of surface the mapped water occupies, which helps separate plausible inundation from look-alikes.

# %%
import odc.stac
from odc.geo.geobox import GeoBox
from odc.geo.geom import BoundingBox
win = pd.read_csv(C.OUT_STATS / "detail_windows.csv")
post_vv = R.read(C.DATA_INT / "s1_post_vv_db.tif")
cat = D.stac_client()
from pyproj import Transformer
to_p = Transformer.from_crs("EPSG:4326", C.CRS_PROC, always_xy=True)
fig, axes = plt.subplots(2, 3, figsize=(13, 9))
fig.subplots_adjust(left=0.02, right=0.98, top=0.88, bottom=0.08, hspace=0.18, wspace=0.05)
opt_rows = []
for j, r in win.iterrows():
    x, y = to_p.transform(r.lon, r.lat)
    gbx = GeoBox.from_bbox(BoundingBox(x - 3000, y - 3000, x + 3000, y + 3000, crs=C.CRS_PROC), resolution=10)
    its = sorted(cat.search(collections=["sentinel-2-l2a"], intersects={"type": "Point", "coordinates": [r.lon, r.lat]},
                            datetime="2024-11-01/2026-03-31", query={"eo:cloud_cover": {"lt": 20}}).items(),
                 key=lambda i: i.properties["eo:cloud_cover"])
    for it in its[:8]:
        ds = odc.stac.load([it], bands=["B04", "B03", "B02"], geobox=gbx).isel(time=0)
        rgb = np.dstack([ds[b].values for b in ("B04", "B03", "B02")]).astype(float)
        if (rgb > 0).mean() > 0.95:
            break
    rgb = np.clip(rgb / np.percentile(rgb[rgb > 0], 98), 0, 1)
    c0, r0 = ~gb.affine * (x - 3000, y + 3000); c0, r0 = int(round(c0)), int(round(r0))
    sl = (slice(r0, r0 + 600), slice(c0, c0 + 600))
    e_ = (x - 3000, x + 3000, y - 3000, y + 3000)
    axes[0, j].imshow(post_vv[sl], cmap="gray", vmin=-25, vmax=0, extent=e_)
    axes[0, j].imshow(perm[sl], cmap=V.binary_cmap("#3182bd"), extent=e_, alpha=0.55)
    axes[0, j].imshow(flood[sl], cmap=V.binary_cmap("#ff2a00"), extent=e_, alpha=0.8)
    axes[1, j].imshow(rgb, extent=e_)
    axes[1, j].contour(flood[sl][::-1], levels=[0.5], colors="#ff2a00", linewidths=0.5, extent=e_)
    axes[0, j].set_title(f"({'abc'[j]}) {r.LGA}, {r.lat:.3f}°N {r.lon:.3f}°E — SAR 30 Jun 2026", fontsize=9)
    axes[1, j].set_title(f"Sentinel-2 true colour {it.datetime:%d %b %Y} ({it.properties['eo:cloud_cover']:.0f}% cloud), red = mapped water", fontsize=8)
    for a_ in axes[:, j]:
        a_.set_xticks([]); a_.set_yticks([]); V.add_scalebar(a_)
    opt_rows.append({"panel": "abc"[j], "sentinel2_item": it.id})
fig.suptitle("Figure · Optical context (pre-event dry season, not contemporaneous) of the three densest mapped clusters", x=0.02, ha="left",
             fontsize=12, fontweight="bold")
fig.text(0.02, 0.015, "Sources: Copernicus Sentinel-1D RTC and Sentinel-2 L2A (ESA) via Microsoft Planetary Computer; reference water from JRC GSW / ESA WorldCover. Analysis: O. E. Agber.",
         fontsize=7)
fig.savefig(C.OUT_FIGS / "optical_context_detail_windows.png", dpi=220); plt.show()
pd.DataFrame(opt_rows).to_csv(C.OUT_STATS / "optical_context_items.csv", index=False)
del post_vv

# %% [markdown]
# **Visual interpretation** (author's reading of the figure; qualitative):
# * **(a) Epe, north-east margin of Lekki Lagoon.** The SAR shows ring-shaped structures with bright rims, and Sentinel-2 shows the same rings as vegetated circles on the turbid lagoon-margin water surface (possibly enclosures used for fishing or floating/emergent vegetation; their nature cannot be verified from imagery alone). Mapped water here records changes of a vegetated *water* surface rather than flooding of dry land. This cluster is the least reliable part of the map and is treated as uncertain.
# * **(b) Ibeju-Lekki, west of a large industrial complex.** Mapped water occupies clearings in grassland/scrub and graded plots of an industrial estate. Pluvial ponding there is physically plausible. However, the regularly spaced detections inside the tank farm (east) coincide with circular storage tanks and are almost certainly industrial look-alikes (e.g. floating tank roofs whose height, and hence radar geometry, changed).
# * **(c) Ibeju-Lekki, industrial zone near the coast.** Mapped water follows drainage lines along roads and patches on bare sand fill, where pluvial ponding is plausible. A string of detections along the beach is more likely caused by changes in wet sand and the swash zone between the two dates (commission).
#
# Overall, the densest clusters combine plausible pluvial ponding with identifiable look-alikes. This supports the cautious reading of the extent figures adopted in the report: the 6.1 km² is an **estimate of detectable open-water change whose errors run in both directions** (look-alike commission in the mapped clusters, omission of urban and vegetated flooding elsewhere); it is not an estimate of the total flooded area.

# %% [markdown]
# ## 5. Uncertainty register

# %%
unc = pd.DataFrame([
    ("SAR physics in dense urban fabric", "Layover, radar shadow and double-bounce between walls and (flooded) ground; streets narrower than 10 m pixels",
     "Under-detection of urban street flooding (omission); possible false positives in shadow zones", "high"),
    ("Rain and wind at overpass", "Press reports describe >12 h of rain on 30 June subsiding ~14:00 WAT, so rain at 06:29 WAT is likely but inferred (no hourly rainfall record); rain and wind roughen water",
     "Wind-roughened flood water looks bright -> omission; rain-cell attenuation can darken land -> commission", "medium-high"),
    ("Acquisition timing", "Single snapshot during the event; rain continued until ~14:00 WAT",
     "Captures morning state, not the maximum extent or duration; water may have expanded after overpass", "high"),
    ("Pre-event wetness", "Lagos government reported flash floods in the preceding two weeks",
     "Water already present on 18 June is excluded -> omission; tested with dry-season and 23 June baselines", "medium"),
    ("Vegetation", "Flooding under emergent vegetation/mangrove increases backscatter (double bounce)",
     "Flooded vegetation not captured by a darkening-based method (omission)", "medium"),
    ("Permanent water mask", "JRC GSW v1.3 is 30 m and ends in 2020; land reclamation (e.g., Eko Atlantic, Lekki) changed shorelines",
     "Shoreline mixed pixels; reclaimed land may be masked or unmasked incorrectly", "low-medium"),
    ("Thresholds", "Automatic split-based Otsu; ±1 dB and -2…-5 dB variations tested", "Quantified by sensitivity range", "quantified"),
    ("DEM", "GLO-30 is a surface model; metre-level vertical error; Lagos relief small", "Weak/biased terrain associations in built-up areas", "medium"),
    ("Population grid", "WorldPop 2025 constrained 100 m model, not a census; uniform distribution assumed inside cells",
     "Exposure estimate uncertain by a large factor locally; bracketed by three estimators", "high"),
    ("Building footprints", "Microsoft ML footprints, imagery of varying date; incomplete in informal/new areas",
     "Under-count of exposed buildings", "medium"),
    ("OpenStreetMap roads", "Volunteered data; completeness varies; no road width", "Road exposure is a length of centreline within mapped water", "medium"),
    ("Pre-event baseline choice", "18 June (S1D), 23 June (S1A) and dry-season median baselines give different maps",
     "Similar total with the 23 June baseline but low spatial agreement (see Jaccard in notebook 03); dry baseline more than doubles the area", "high"),
    ("Exposure geometry", "Buildings and roads lie mostly beside, not inside, mapped water; 10 m edges",
     "Building and road counts change by a factor of 2-3 for 10-20 m edge changes (exposure_sensitivity.csv)", "high"),
    ("Boundary/coverage", "Track 95 misses ~75 % of Badagry LGA; state boundary generalisation", "No statement possible for uncovered area", "known"),
], columns=["source", "description", "likely effect on results", "severity"])
unc.to_csv(C.OUT_STATS / "uncertainty_register.csv", index=False)
unc

# %% [markdown]
# ## 6. Map 10 – Final composite research map

# %%
FD = 5
def block_mean(a, f=FD):
    h, w = (a.shape[0] // f) * f, (a.shape[1] // f) * f
    return a[:h, :w].reshape(h // f, f, w // f, f).mean(axis=(1, 3))
h_, w_ = (st_mask.shape[0] // FD) * FD, (st_mask.shape[1] // FD) * FD
ext_d = (gb.affine.c, gb.affine.c + w_ * RES, gb.affine.f - h_ * RES, gb.affine.f)
b = st.total_bounds; bounds = (b[0] - 1500, b[1] - 1500, b[2] + 1500, b[3] + 1500)
lga_t = pd.read_csv(C.OUT_STATS / "exposure_by_lga.csv")
lc = pd.read_csv(C.OUT_STATS / "inundation_by_landcover.csv")

FW, FH = 14.0, 8.2
fig = plt.figure(figsize=(FW, FH))
map_w = 0.93
map_h = map_w * FW * (bounds[3] - bounds[1]) / (bounds[2] - bounds[0]) / FH
ax = fig.add_axes([0.05, 0.875 - map_h, map_w, map_h])
ax.set_xlim(bounds[0], bounds[2]); ax.set_ylim(bounds[1], bounds[3]); ax.set_aspect("equal")
ax.imshow(np.where(block_mean(st_mask.astype('float32')) > 0, 1, 0), extent=ext_d, cmap=V.binary_cmap("#f4f1ea"), interpolation="nearest")
ax.imshow(block_mean((wc == 50).astype("float32")) > 0.5, extent=ext_d, cmap=V.binary_cmap("#d6d0c6"), interpolation="nearest")
ax.imshow(block_mean(perm.astype("float32")) > 0.5, extent=ext_d, cmap=V.binary_cmap("#9ecae1"), interpolation="nearest")
ax.imshow(np.where(block_mean((st_mask & ~domain).astype("float32")) > 0.5, 1, 0), extent=ext_d, cmap=V.binary_cmap("#e3e3e3"), interpolation="nearest")
fq = block_mean(np.where(domain, freq, 0).astype("float32"))
im = ax.imshow(np.where(fq >= 1, fq, np.nan), extent=ext_d, cmap="YlOrRd", vmin=0, vmax=20, interpolation="nearest", zorder=3)
V.fade_outside(ax, st, bounds, alpha=0.85)
lg.boundary.plot(ax=ax, color="#666", lw=0.35, zorder=5); st.boundary.plot(ax=ax, color="black", lw=1, zorder=6)
ax.set_xlabel(""); ax.set_ylabel("")
V.add_graticule(ax); V.add_north_arrow(ax); V.add_scalebar(ax)
# legend and colour bar sit in the empty (outside-Lagos) north-west corner, clear of the mapped area
cax = ax.inset_axes([0.015, 0.56, 0.17, 0.03]); cb = fig.colorbar(im, cax=cax, orientation="horizontal")
cb.set_label("detection frequency (of 20 configurations)", fontsize=7); cb.ax.xaxis.set_label_position("top"); cb.ax.tick_params(labelsize=6)
ax.legend(handles=[V.patch("#9ecae1", "Reference (permanent) water"), V.patch("#d6d0c6", "Built-up"), V.patch("#e3e3e3", "No SAR coverage")],
          loc="upper left", fontsize=7, framealpha=0.9)
ax.set_title(f"(a) New open surface water detected on 30 June 2026 — primary map {summ['flood_km2_primary']:.1f} km², "
             f"threshold range {summ['flood_km2_range_20cfg'][0]:.1f}–{summ['flood_km2_range_20cfg'][1]:.1f} km²", fontsize=10, loc="left")
# (b) LGA bar chart
row_y = 0.10
row_h = 0.875 - map_h - 0.22 - row_y + 0.10
axb = fig.add_axes([0.11, row_y, 0.20, row_h])
t = lga_t.sort_values("inundated_km2", ascending=True).tail(10)
axb.barh(t.LGA, t.inundated_km2, color="#e8412c")
axb.set_xlabel("mapped new open water (km²)"); axb.set_title("(b) Top 10 LGAs by mapped new open water", fontsize=10, loc="left")
axb.tick_params(axis="y", labelsize=8)
# (c) land cover
axc = fig.add_axes([0.48, row_y, 0.20, row_h])
l2 = lc[lc.inundated_km2 > 0].sort_values("inundated_km2")
axc.barh(l2.worldcover_2021, 100 * l2.share_of_inundation, color="#7f6a4f")
axc.set_xlabel("% of mapped new open water"); axc.set_title("(c) Pre-event land cover of mapped pixels", fontsize=10, loc="left")
axc.tick_params(axis="y", labelsize=8)
# (d) key exposure numbers
axd = fig.add_axes([0.75, row_y, 0.23, row_h]); axd.set_axis_off()
pe = expo["population"]; be = expo["buildings"]
txt = [("Modelled population overlapping mapped water*", f"{pe['exposed_areal_weighted']:,.0f}",
        f"range {pe['exposed_majority_cell']:,.0f} – {pe['exposed_any_overlap']:,.0f}"),
       ("Building footprints intersecting", f"{be['buildings_intersecting_flood']:,}",
        f"{expo['sensitivity']['buildings_shift20m_min']}–{expo['sensitivity']['buildings_shift20m_max']} if edges shift 20 m; {expo['sensitivity']['buildings_buffer20m']} with +20 m buffer"),
       ("Road centreline within mapped water", f"{expo['roads_km_inundated']:,.1f} km",
        f"{expo['sensitivity']['road_km_shift20m_min']:.2f}–{expo['sensitivity']['road_km_shift20m_max']:.2f} km if edges shift 20 m; {expo['sensitivity']['road_km_buffer20m']:.1f} km with +20 m buffer"),
       ("Water classifier vs JRC (pre-event VV)", f"F1 = {val.set_index('layer').loc['pre_vv','f1']:.2f}", "not a flood accuracy (no reference exists)")]
axd.set_title("(d) Spatial overlap and evidence summary", fontsize=10, loc="left")
for i, (k, v, s) in enumerate(txt):
    y = 0.92 - i * 0.25
    axd.text(0.0, y, k, fontsize=8.5, color="#444", transform=axd.transAxes)
    axd.text(0.0, y - 0.09, v, fontsize=15, fontweight="bold", color="#b30000", transform=axd.transAxes)
    axd.text(0.0, y - 0.15, s, fontsize=7.5, color="#555", transform=axd.transAxes)
fig.text(0.05, 0.965, "Map 10 · Sentinel-1 surface-water change and spatial exposure, Lagos flood of 28 June – 1 July 2026",
         fontsize=14, fontweight="bold", ha="left")
fig.text(0.05, 0.935, "Sentinel-1D RTC γ⁰ (Planetary Computer), orbit 95 desc.; 18 June vs 30 June 2026 05:29 UTC; VV change detection, split-based Otsu. "
         "* Spatial overlap with a modelled population, not people affected.", fontsize=8.5, color="#444", ha="left")
V.add_footer(fig, "Copernicus Sentinel-1 (ESA) via Microsoft Planetary Computer; JRC GSW v1.3 (1984–2020); ESA WorldCover 2021; Copernicus DEM GLO-30;\n"
             "WorldPop 2025 R2025A; Microsoft Building Footprints (ODbL); © OpenStreetMap contributors (ODbL); geoBoundaries (GRID3, CC BY 4.0).")
V.save(fig, "map10_final_composite")
