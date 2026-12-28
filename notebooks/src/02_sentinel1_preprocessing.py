# %% [markdown]
# # 02 · Sentinel-1 preprocessing and pre/post backscatter analysis
#
# **Input product.** Microsoft Planetary Computer `sentinel-1-rtc`: Sentinel-1 IW GRD-HD scenes processed by the producer (Catalyst/PCI) to **radiometrically terrain-corrected gamma-nought (γ⁰)**, linear power, 10 m pixels, UTM. This is a different product from the Google Earth Engine `COPERNICUS/S1_GRD` collection (σ⁰ in dB, ellipsoid-based radiometry). The table below states exactly which corrections were applied where.
#
# | Step | Applied by | Notes |
# |---|---|---|
# | Orbit file (restituted, `RESORB`) | producer | from item metadata `s1:orbit_source` |
# | GRD border-noise removal | producer | |
# | Thermal-noise removal | producer | |
# | Radiometric calibration | producer | |
# | Radiometric terrain flattening (γ⁰) | producer | Copernicus GLO-30 DEM; Lagos is very flat so the effect is small |
# | Orthorectification / geocoding to 10 m UTM | producer | |
# | Grid alignment to a fixed analysis grid | **this study** | same 10 m lattice as the product, so nearest-neighbour = no resampling |
# | Validity masking (non-positive, NaN, swath edge) | **this study** | |
# | Speckle filtering: Lee 5×5, ENL-based | **this study** | in linear power, *before* dB conversion |
# | Linear → dB | **this study** | `10·log10(γ⁰)` |
# | Clipping to Lagos State | **this study** | |
# | Dry-season temporal median (Dec 2025–Feb 2026) | **this study** | robustness baseline, notebook 03 |
#
# Not applied: no multi-temporal speckle filter on the event images (to avoid mixing dates), no incidence-angle normalisation (unnecessary: all images share one track).

# %%
import sys, json, gc
from pathlib import Path
sys.path.insert(0, str(Path.cwd().parent))
import numpy as np, pandas as pd, matplotlib.pyplot as plt, geopandas as gpd
from src import config as C, data_acquisition as D, raster_io as R, preprocessing as P, visualisation as V
gb = D.get_geobox()
state = D.get_lagos_state(); lgas = D.get_lagos_lgas()
st = state.to_crs(C.CRS_PROC); lg = lgas.to_crs(C.CRS_PROC)
st_mask = R.rasterize_polygons(state, gb).astype(bool)
ext = V.raster_extent(gb.affine, gb.shape)
log = json.loads((C.DATA_INT / "s1_download_log.json").read_text()) if (C.DATA_INT / "s1_download_log.json").exists() else {}
print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != "items"} for k, v in log.items()}, indent=1))

# %% [markdown]
# ## 1. Equivalent Number of Looks (ENL)
# The Lee filter needs the speckle coefficient of variation, Cu = 1/√ENL. The product metadata report ENL = 4.4 for the GRD-HD input. Because RTC processing and resampling can change the effective ENL, we also estimate it empirically: ENL = μ²/σ² over the most homogeneous 32×32 windows of the unfiltered post-event VV image (the 95th percentile of window ENL values, i.e. windows least affected by real texture).

# %%
vv_post = R.read(C.DATA_INT / "s1_post_vv.tif")
win = 32
rows, cols = vv_post.shape
enls = []
rng = np.random.default_rng(0)
for _ in range(6000):
    r = rng.integers(0, rows - win); c = rng.integers(0, cols - win)
    w = vv_post[r:r + win, c:c + win]
    if np.isfinite(w).all() and st_mask[r:r + win, c:c + win].all():
        enls.append(w.mean() ** 2 / w.var())
enls = np.array(enls)
ENL_META = 4.4
print(f"windows: {len(enls)} | median window ENL {np.median(enls):.2f} | 95th pct {np.percentile(enls, 95):.2f} | metadata {ENL_META}")
ENL = ENL_META
print(f"Using ENL = {ENL} (product metadata). The most homogeneous windows reach a higher empirical ENL, so 4.4 slightly over-estimates speckle and errs towards stronger smoothing.")

# %% [markdown]
# ## 2. Speckle filtering and dB conversion
# Each image/polarisation is filtered (Lee 5×5, ENL-based multiplicative model), converted to dB and written to `data/intermediate/s1_<date>_<pol>_db.tif`. The dry-season median is already a 12+-scene temporal average (speckle strongly reduced), so it is only converted to dB.

# %%
stats = []
def process(src_name, out_name, filt=True):
    a = R.read(C.DATA_INT / f"{src_name}.tif")
    a = np.where(a > 0, a, np.nan).astype("float32")
    raw_db = P.lin_to_db(a)
    f = P.lee_filter(a, C.SPECKLE_FILTER_SIZE, enl=ENL) if filt else a
    fdb = P.lin_to_db(f)
    R.write(fdb, C.DATA_INT / f"{out_name}_db.tif", gb, units="gamma0 dB", speckle_filter=f"Lee {C.SPECKLE_FILTER_SIZE}x{C.SPECKLE_FILTER_SIZE} ENL={ENL}" if filt else "none (temporal median)")
    m = st_mask & np.isfinite(fdb)
    stats.append({"layer": out_name, "valid_share_of_state": m.sum() / st_mask.sum(),
                  "raw_mean_db": np.nanmean(raw_db[m]), "filtered_mean_db": np.nanmean(fdb[m]),
                  "raw_std_db": np.nanstd(raw_db[m]), "filtered_std_db": np.nanstd(fdb[m]),
                  "p05_db": np.nanpercentile(fdb[m], 5), "median_db": np.nanmedian(fdb[m]), "p95_db": np.nanpercentile(fdb[m], 95)})
    del a, raw_db, f, fdb; gc.collect()

for tag in ("pre", "post", "recession", "prealt"):
    for pol in ("vv", "vh"):
        if (C.DATA_INT / f"s1_{tag}_{pol}.tif").exists():
            process(f"s1_{tag}_{pol}", f"s1_{tag}_{pol}")
for pol in ("vv", "vh"):
    if (C.DATA_INT / f"dry_median_{pol}.tif").exists():
        process(f"dry_median_{pol}", f"s1_dry_{pol}", filt=False)
stats = pd.DataFrame(stats)
stats.to_csv(C.OUT_STATS / "backscatter_statistics.csv", index=False)
stats.round(2)

# %% [markdown]
# ## 3. Effect of the speckle filter (detail, Lekki peninsula)

# %%
r0, c0, n = 2600, 13000, 600
raw = P.lin_to_db(vv_post[r0:r0 + n, c0:c0 + n])
filt = R.read(C.DATA_INT / "s1_post_vv_db.tif")[r0:r0 + n, c0:c0 + n]
fig, ax = plt.subplots(1, 3, figsize=(12, 4.2))
for a_, img, t in [(ax[0], raw, "VV γ⁰ unfiltered"), (ax[1], filt, f"VV γ⁰ Lee {C.SPECKLE_FILTER_SIZE}×{C.SPECKLE_FILTER_SIZE}")]:
    im = a_.imshow(img, cmap="gray", vmin=-25, vmax=0); a_.set_title(t, fontsize=10); a_.set_axis_off()
plt.colorbar(im, ax=ax[:2], shrink=0.8, label="dB")
ax[2].hist(raw[np.isfinite(raw)], 150, range=(-35, 5), alpha=0.6, label="unfiltered", color="grey")
ax[2].hist(filt[np.isfinite(filt)], 150, range=(-35, 5), alpha=0.6, label="Lee filtered", color="C0")
ax[2].set_xlabel("VV γ⁰ (dB)"); ax[2].legend(fontsize=8); ax[2].set_title("Histogram (6 × 6 km window)", fontsize=10)
fig.suptitle("Speckle filtering, 30 June 2026 Sentinel-1D, 6 × 6 km window", fontsize=11, x=0.01, ha="left")
fig.savefig(C.OUT_FIGS / "speckle_filter_effect.png", dpi=250, bbox_inches="tight"); plt.show()
del vv_post, raw, filt; gc.collect()

# %% [markdown]
# ## 4. Backscatter distributions inside Lagos State

# %%
fig, axes = plt.subplots(1, 2, figsize=(11, 3.6), sharey=True)
for ax, pol in zip(axes, ("vv", "vh")):
    for tag, col in [("dry", "#999"), ("pre", "#1b9e77"), ("post", "#e8412c"), ("recession", "#7570b3")]:
        p = C.DATA_INT / f"s1_{tag}_{pol}_db.tif"
        if not p.exists():
            continue
        a = R.read(p)[st_mask][::7]
        ax.hist(a[np.isfinite(a)], 200, range=(-35, 5), histtype="step", lw=1.2, density=True, color=col, label=tag)
    ax.set_title(f"{pol.upper()} γ⁰, Lagos State (track 95 coverage)", fontsize=10); ax.set_xlabel("dB")
    ax.legend(fontsize=8)
axes[0].set_ylabel("density")
fig.tight_layout(); fig.savefig(C.OUT_FIGS / "backscatter_histograms.png", dpi=250); plt.show()

# %% [markdown]
# Note that the filtered dB means are a few tenths of a dB higher than the raw dB means. This is expected: averaging speckled values in dB (a log transform) under-estimates the mean power, and filtering in the linear domain removes that bias. Both histograms are bimodal: the low mode (≈ −20 to −25 dB VV) is smooth open water (lagoons, creeks, ocean fringe), the main mode is land. The post-event land mode is shifted slightly towards higher values, consistent with wetter soils and vegetation after two days of rain (higher dielectric constant). This general brightening must not be confused with flooding, and it argues for a change threshold that is clearly larger than the background shift.
#
# ## 5. Maps 02–04: pre-event, post-event and change

# %%
F = 5  # display decimation (50 m) for state-wide maps; analysis uses full 10 m
def dec(a): return a[::F, ::F]
b = st.total_bounds
bounds = (b[0] - 1500, b[1] - 1500, b[2] + 1500, b[3] + 1500)
outside = dec(~st_mask)
SRC = "Copernicus Sentinel-1D IW GRD (ESA), RTC γ⁰ via Microsoft Planetary Computer; geoBoundaries (GRID3, CC BY 4.0)."

def sar_map(tag, num, title, sub, cap_date):
    db = R.read(C.DATA_INT / f"s1_{tag}_vv_db.tif")
    d = dec(db); d = np.where(outside, np.nan, d)
    nod = np.where(~outside & ~np.isfinite(d), 1, 0)
    fig, ax = V.map_frame(bounds, title, sub)
    im = ax.imshow(d, extent=ext, cmap="gray", vmin=-25, vmax=0, interpolation="nearest")
    ax.imshow(nod, extent=ext, cmap=V.binary_cmap("#f3d9b1"), interpolation="nearest")
    lg.boundary.plot(ax=ax, color="#ffd23f", lw=0.4, alpha=0.8); st.boundary.plot(ax=ax, color="#ffd23f", lw=1.0)
    cax = ax.inset_axes([0.73, 0.94, 0.18, 0.025]); cb = fig.colorbar(im, cax=cax, orientation="horizontal")
    cb.set_label("VV γ⁰ (dB)", fontsize=7); cb.ax.tick_params(labelsize=6)
    V.finish_map(fig, ax, SRC, legend_handles=[V.patch("#f3d9b1", "No SAR coverage (outside track 95 swath)"),
                 plt.Line2D([], [], color="#ffd23f", lw=1, label="State / LGA boundary")], legend_loc="lower right")
    V.save(fig, f"map{num:02d}_{tag}_event_vv")
    del db

sar_map("pre", 2, "Map 02 · Pre-event Sentinel-1 VV backscatter, 18 June 2026",
        "Sentinel-1D, descending relative orbit 95, 05:29 UTC; Lee 5×5 filtered γ⁰. Dark = smooth surfaces (open water), bright = urban/rough surfaces", "18 June")
sar_map("post", 3, "Map 03 · Post-event Sentinel-1 VV backscatter, 30 June 2026",
        "Sentinel-1D, descending relative orbit 95, 05:29 UTC (06:29 WAT), on the documented main flood day; bright lagoon patches are consistent with rain cells or wind roughening (interpretation)", "30 June")

# %%
pre = R.read(C.DATA_INT / "s1_pre_vv_db.tif"); post = R.read(C.DATA_INT / "s1_post_vv_db.tif")
diff = P.change_db(pre, post)
R.write(diff.astype("float32"), C.DATA_INT / "s1_change_vv_db.tif", gb, definition="post(30 Jun) - pre(18 Jun) VV dB")
m = st_mask & np.isfinite(diff)
print(f"VV change inside state: median {np.nanmedian(diff[m]):+.2f} dB, IQR [{np.nanpercentile(diff[m],25):+.2f}, {np.nanpercentile(diff[m],75):+.2f}] dB; "
      f"share < -3 dB: {(diff[m] < -3).mean():.1%}; share > +3 dB: {(diff[m] > 3).mean():.1%}")
d = np.where(outside, np.nan, dec(diff))
fig, ax = V.map_frame(bounds, "Map 04 · Sentinel-1 VV backscatter change, 30 June minus 18 June 2026",
                      "Log-ratio change (dB). Red: strong decrease (candidate new open water); blue: increase (wetter soils, rain cells, wind-roughened water, double bounce)")
im = ax.imshow(d, extent=ext, cmap="RdBu", vmin=-8, vmax=8, interpolation="nearest")
ax.imshow(np.where(~outside & ~np.isfinite(d), 1, 0), extent=ext, cmap=V.binary_cmap("#e5e5e5"), interpolation="nearest")
lg.boundary.plot(ax=ax, color="#333", lw=0.35); st.boundary.plot(ax=ax, color="black", lw=1.0)
cax = ax.inset_axes([0.73, 0.94, 0.18, 0.025]); cb = fig.colorbar(im, cax=cax, orientation="horizontal", extend="both")
cb.set_label("ΔVV (dB)", fontsize=7); cb.ax.tick_params(labelsize=6)
V.finish_map(fig, ax, SRC, legend_handles=[V.patch("#e5e5e5", "No SAR coverage")], legend_loc="lower right")
V.save(fig, "map04_change_vv")

# %% [markdown]
# ### Multi-temporal RGB composite
# R = pre-event VV, G = post-event VV, B = post-event VV. Surfaces that became dark (new water) appear **red**; surfaces that brightened appear **cyan**; unchanged surfaces appear in grey tones.

# %%
def stretch(a, lo=-25, hi=0): return np.clip((a - lo) / (hi - lo), 0, 1)
rgb = np.dstack([stretch(dec(pre)), stretch(dec(post)), stretch(dec(post))])
rgb[np.isnan(rgb)] = 1
rgb[outside] = 1
fig, ax = V.map_frame(bounds, "Figure · Multi-temporal SAR composite (R: 18 Jun VV, G/B: 30 Jun VV)",
                      "Red = backscatter decrease (candidate inundation); cyan = increase; grey = stable")
ax.imshow(rgb, extent=ext, interpolation="nearest")
st.boundary.plot(ax=ax, color="#ffd23f", lw=0.9)
V.finish_map(fig, ax, SRC)
V.save(fig, "fig_rgb_change_composite", outdir=C.OUT_FIGS)
del pre, post, diff, rgb; gc.collect()

# %% [markdown]
# **Observations (from the maps and statistics above, before classification):**
# * The largest coherent decreases occur in the low-lying wetland and farmland belt of **Ibeju-Lekki and Epe** (south of Lekki Lagoon), along the northern lagoon shore (Ikorodu) and in creek-fringe areas.
# * Dense urban Lagos (Lagos Island, Victoria Island, Ikeja, Surulere, Mushin) shows little coherent decrease. This is expected for C-band SAR: street-level flooding between buildings is narrower than a 10 m pixel and is masked by building layover, shadow and double-bounce returns; it can even *increase* backscatter.
# * Bright features on Lagos and Lekki lagoons in the post-event image are caused by rain cells and wind roughening at the time of the overpass. They affect permanent water, which is excluded from the flood class.
