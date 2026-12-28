# %% [markdown]
# # 01 · Data exploration, event selection and Sentinel-1 availability
#
# **Project:** Sentinel-1 SAR-Based Surface-Water Change Detection and Spatial Exposure Assessment During the June 2026 Lagos Flood Event
# **Author:** Oryina Emmanuel Agber
#
# This notebook
# 1. defines the study area from an authoritative boundary,
# 2. screens documented Lagos flood events against the actual Sentinel-1 archive,
# 3. selects the most defensible event and acquisition pair, and records the product identifiers,
# 4. produces the study-area map (Map 01) and a data-availability report.
#
# All Sentinel-1 metadata below are queried live from the Microsoft Planetary Computer STAC API; nothing is typed in by hand except the dates of documented flood reports.

# %%
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path.cwd().parent))
import numpy as np
import pandas as pd
import geopandas as gpd
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from shapely.geometry import shape, box
from src import config as C, data_acquisition as D, raster_io as R, visualisation as V
pd.set_option("display.width", 200, "display.max_columns", 20)

# %% [markdown]
# ## 1. Study area
# The Lagos State boundary and its 20 Local Government Areas (LGAs) come from **geoBoundaries gbOpen** (source: GRID3 Nigeria, boundary year 2022, CC BY 4.0). We work at state level ("Lagos State"), which is larger than the continuously built-up Lagos metropolitan area: it also contains the rural/peri-urban LGAs of Epe, Ibeju-Lekki, Badagry and much of Ikorodu, as well as large lagoon surfaces.

# %%
state = D.get_lagos_state()
lgas = D.get_lagos_lgas()
meta1 = json.loads((C.DATA_RAW / "geoBoundaries_NGA_ADM1_meta.json").read_text())
area_state = state.to_crs(C.CRS_EQUAL_AREA).area.iloc[0] / 1e6
lgas["area_km2"] = lgas.to_crs(C.CRS_EQUAL_AREA).area / 1e6
print(f"Boundary: {meta1['boundaryID']} | source {meta1['boundarySource']} | year {meta1['boundaryYearRepresented']} | {meta1['boundaryLicense']}")
print(f"Lagos State area (LAEA, incl. lagoons): {area_state:,.1f} km2; LGAs: {len(lgas)}")
lgas[["shapeName", "area_km2"]].sort_values("area_km2", ascending=False).round(1).reset_index(drop=True)

# %% [markdown]
# ## 2. Screening documented flood events against the Sentinel-1 archive
#
# Lagos floods are mostly **pluvial flash floods**: intense convective rain overwhelms drainage and water recedes within hours to a few days. A SAR image therefore only captures the event if it is acquired during or very shortly after the rain. Three well-documented recent events were screened:
#
# | Event | Documentary evidence |
# |---|---|
# | 15–16 July 2021 | NiMet reported 125 mm (Oshodi) and 66 mm (Ikeja); flooding on Victoria Island, Lekki, Ikoyi, Ajah (Daily Trust, 21 Jul 2021; ThisDay, 17 Jul 2021) |
# | early August 2025 | NiMet warning of intense rain 4–6 Aug; flooding in Ikorodu after ~14 h of rain, Lekki/Agungi (Sahara Reporters 5 Aug 2025; Nairametrics 7 Aug 2025; Vanguard Aug 2025) |
# | 28 June – 1 July 2026 | Rain began Sunday 28 June, >12 h torrential rain on Tuesday 30 June; flooding in Victoria Island, Lekki, Ikoyi, Ikeja, Gbagada, Oworonsoki, Maryland, Mushin, Ikorodu, Ajah, Isashi/Ojo (Vanguard via AllAfrica, 1 Jul 2026; Premium Times via AllAfrica, 1–2 Jul 2026) |
#
# For each event we query every Sentinel-1 acquisition over Lagos and record, for the first three acquisitions from two days before the **documented main flood day** onwards, how many days after that flood day the image was taken and whether a same-track pre-event image exists.
#
# **What the timing columns mean.** The press reports give the *day* of the worst flooding, not the hour of the flood peak, and no gauge or hourly rainfall record was available. The timing is therefore expressed relative to the start of the documented flood day (00:00 WAT), not relative to a flood peak. An earlier version of this notebook used an assumed peak hour (06:00 WAT on 30 June 2026) and reported a "0.5 h lag from peak"; that figure was an artefact of the assumed hour and has been removed.

# %%
events = pd.DataFrame([
    # flood_day = day on which the press documents the main flooding (local date, WAT)
    {"event": "July 2021", "flood_day": "2021-07-16", "window": "2021-06-20/2021-08-05"},
    {"event": "August 2025", "flood_day": "2025-08-05", "window": "2025-07-10/2025-08-25"},
    {"event": "June 2026", "flood_day": "2026-06-30", "window": "2026-06-05/2026-07-15"},
])
aoi = state.geometry.iloc[0]
rows = []
acq_tables = {}
for _, ev in events.iterrows():
    items = D.search_sentinel1(ev["window"])
    t = D.sentinel1_metadata_table(items, aoi_geom=aoi)
    acq_tables[ev["event"]] = t
    # start of the documented flood day, 00:00 WAT (= UTC+1), expressed in UTC
    day0 = pd.Timestamp(ev["flood_day"]) - pd.Timedelta(hours=1)
    screen_start = day0 - pd.Timedelta(days=2)   # screening convention: from two days before the flood day
    post = t[t["acquired_utc"] >= screen_start].sort_values("acquired_utc")
    for _, p in post.head(3).iterrows():
        pre = t[(t["relative_orbit"] == p["relative_orbit"]) & (t["acquired_utc"] < screen_start)]
        wat = p["acquired_utc"] + pd.Timedelta(hours=1)
        rows.append({"event": ev["event"], "documented_flood_day": ev["flood_day"],
                     "post_acq_utc": p["acquired_utc"], "post_acq_wat": wat, "platform": p["platform"],
                     "track": f"{p['orbit_state'][:4]} {p['relative_orbit']}",
                     "days_after_flood_day": (wat.normalize() - pd.Timestamp(ev["flood_day"])).days,
                     "hours_after_flood_day_start": round((p["acquired_utc"] - day0).total_seconds() / 3600, 1),
                     "aoi_coverage": p["aoi_coverage_frac"],
                     "same_track_pre": pre["acquired_utc"].max() if len(pre) else None})
screen = pd.DataFrame(rows)
screen.to_csv(C.OUT_STATS / "event_screening.csv", index=False)
screen

# %% [markdown]
# **Interpretation.**
# * **July 2021** – only Sentinel-1A was imaging Lagos (no Sentinel-1B acquisitions here); the first acquisition after the 16 July rain is ~3 days later (19 July). Much urban surface water would already have drained.
# * **August 2025** – Sentinel-1B had failed (Dec 2021) and Sentinel-1C was not yet acquiring over Lagos; the first post-rain image is ~3 days later on a different track to the last pre-event image on that track.
# * **June 2026** – the Sentinel-1 constellation was restored (S1A + S1C + S1D). A Sentinel-1D descending acquisition at **05:29 UTC (06:29 WAT) on 30 June 2026** falls on the day the press reports as the worst day of flooding, and the same satellite imaged the same relative orbit (95) 12 days earlier (18 June) and 12 days later (12 July). A Sentinel-1A ascending image (track 1) also exists for the evening of 28 June, the day the rain began; it was not used because the reports place the main flooding on 30 June and its same-track pre-image is from 16 June. Whether rain was falling at the moment of the 30 June overpass is **inferred** from reports of "over 12 hours" of rain that subsided around 14:00 WAT; no hourly rainfall or gauge record was available to confirm it, and the hour of the flood peak is unknown.
#
# **Selected event: 28 June – 1 July 2026.** It has the strongest combination of (i) multiple independent press reports, (ii) a SAR acquisition on the documented main flood day, (iii) an exact-repeat-geometry pre-event image from the same sensor, and (iv) a post-event image for recession analysis.
#
# Caveats recorded at selection time: the rain was still falling for several hours after the overpass (the press reports the downpour subsiding around 14:00 WAT), so the image captures the *morning* state of the flood, not necessarily its maximum; Lagos government statements also mention flash flooding "over the last two weeks", so the 18 June pre-event image may not be perfectly dry. A dry-season baseline composite is therefore used as a robustness check (notebook 03).

# %% [markdown]
# ## 3. Full acquisition record for the event window

# %%
t26 = acq_tables["June 2026"].copy()
t26["acquired_wat"] = t26["acquired_utc"] + pd.Timedelta(hours=1)
cols = ["product_id", "acquired_utc", "acquired_wat", "platform", "orbit_state", "relative_orbit",
        "absolute_orbit", "instrument_mode", "polarizations", "aoi_coverage_frac"]
t26[cols].to_csv(C.OUT_STATS / "sentinel1_acquisitions_event_window_2026.csv", index=False)
t26[cols]

# %% [markdown]
# ### Selected acquisitions

# %%
role = {C.PRE_DATE: "pre-event", C.POST_DATE: "post-event (documented flood day)", C.RECESSION_DATE: "recession"}
sel = t26[(t26["relative_orbit"] == C.S1_RELATIVE_ORBIT) &
          (t26["acquired_utc"].dt.strftime("%Y-%m-%d").isin(role))].copy()
sel.insert(0, "role", sel["acquired_utc"].dt.strftime("%Y-%m-%d").map(role))
sel["days_from_post"] = (sel["acquired_utc"] - sel.loc[sel["role"].str.startswith("post"), "acquired_utc"].iloc[0]).dt.days
sel[["role"] + cols + ["days_from_post"]].to_csv(C.OUT_STATS / "sentinel1_selected_acquisitions.csv", index=False)
sel[["role", "product_id", "acquired_utc", "platform", "orbit_state", "relative_orbit", "aoi_coverage_frac", "days_from_post"]]

# %% [markdown]
# All three images: same platform (Sentinel-1D), same relative orbit (95, descending), IW mode, VV+VH, 12-day repeat. Identical viewing geometry means differences in backscatter are attributable to changes on the ground (or in surface moisture / wind), not to incidence-angle or layover/shadow differences.
#
# ### Dry-season reference acquisitions (same track)

# %%
dry = D.sentinel1_metadata_table(D.search_sentinel1(C.DRY_BASELINE_WINDOW), aoi_geom=aoi)
dry = dry[dry["relative_orbit"] == C.S1_RELATIVE_ORBIT]
dry = dry.assign(acquired_wat=dry["acquired_utc"] + pd.Timedelta(hours=1))
dry[cols].to_csv(C.OUT_STATS / "sentinel1_dry_baseline_acquisitions.csv", index=False)
print(f"{len(dry)} acquisitions on track {C.S1_RELATIVE_ORBIT} in {C.DRY_BASELINE_WINDOW}:", dry["platform"].value_counts().to_dict())
dry[["product_id", "acquired_utc", "platform"]]

# %% [markdown]
# ## 4. Availability timeline, January–August 2026

# %%
year = D.sentinel1_metadata_table(D.search_sentinel1("2026-01-01/2026-08-31"), aoi_geom=aoi)
year.to_csv(C.OUT_STATS / "sentinel1_acquisitions_2026_jan_aug.csv", index=False)
fig, ax = plt.subplots(figsize=(11, 3.4))
tracks = sorted(year["relative_orbit"].unique())
colors = {"sentinel-1a": "#1b9e77", "sentinel-1c": "#d95f02", "sentinel-1d": "#7570b3"}
for i, trk in enumerate(tracks):
    sub = year[year["relative_orbit"] == trk]
    for plat, g in sub.groupby("platform"):
        ax.scatter(g["acquired_utc"], [i] * len(g), s=18 + 60 * g["aoi_coverage_frac"], color=colors.get(plat, "grey"),
                   label=plat.upper().replace("SENTINEL-", "S"), edgecolor="k", lw=0.3, zorder=3)
ax.axvspan(pd.Timestamp("2026-06-28"), pd.Timestamp("2026-07-01 23:59"), color="#e8412c", alpha=0.25, label="documented flood event")
for d, lab in [(C.PRE_DATE, "pre"), (C.POST_DATE, "post"), (C.RECESSION_DATE, "recession")]:
    ax.annotate(lab, (pd.Timestamp(d), tracks.index(C.S1_RELATIVE_ORBIT)), xytext=(0, 9), textcoords="offset points",
                ha="center", fontsize=7, fontweight="bold")
ax.set_yticks(range(len(tracks)))
ax.set_yticklabels([f"rel. orbit {t} ({year[year.relative_orbit == t].orbit_state.iloc[0][:4]}.)" for t in tracks], fontsize=8)
h, l = ax.get_legend_handles_labels()
uniq = dict(zip(l, h))
ax.legend(uniq.values(), uniq.keys(), fontsize=7, loc="upper left", ncol=5)
ax.set_ylim(-0.6, len(tracks) - 0.1)
ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
ax.set_title("Sentinel-1 IW acquisitions intersecting Lagos State, Jan–Aug 2026 (marker size ∝ coverage of the state)", fontsize=10, loc="left")
ax.grid(axis="x", ls=":", lw=0.4)
fig.text(0.01, 0.01, "Source: Copernicus Sentinel-1 metadata via Microsoft Planetary Computer STAC (sentinel-1-rtc). Analysis: O. E. Agber.", fontsize=6.5)
fig.tight_layout(rect=(0, 0.03, 1, 1))
fig.savefig(C.OUT_FIGS / "sentinel1_availability_2026.png", dpi=300)
plt.show()
print(year.groupby(["relative_orbit", "orbit_state", "platform"]).size().rename("n_acquisitions"))

# %% [markdown]
# ## 5. Map 01 – Study area and location

# %%
gb = D.get_geobox()
from rasterio.enums import Resampling
import rasterio
def read_dec(name, f=5):
    with rasterio.open(C.DATA_INT / f"{name}.tif") as s:
        a = s.read(1, out_shape=(s.height // f, s.width // f), resampling=Resampling.nearest)
    return a
occ = read_dec("jrc_gsw_occurrence")
wc = read_dec("esa_worldcover_2021")
items_post = [it for it in D.search_sentinel1(f"{C.POST_DATE}/{C.POST_DATE}") if it.properties["sat:relative_orbit"] == C.S1_RELATIVE_ORBIT]
foot = gpd.GeoDataFrame(geometry=[shape(items_post[0].geometry)], crs=C.CRS_GEO).to_crs(C.CRS_PROC)
st = state.to_crs(C.CRS_PROC); lg = lgas.to_crs(C.CRS_PROC)
ext = V.raster_extent(gb.affine, gb.shape)
b = st.total_bounds
bounds = (b[0] - 1500, b[1] - 1500, b[2] + 1500, b[3] + 1500)
fig, ax = V.map_frame(bounds, "Map 01 · Study area: Lagos State, Nigeria",
                      "20 Local Government Areas (LGAs), permanent water bodies, built-up land and the Sentinel-1 track used (relative orbit 95, descending)")
built = np.where(wc == 50, 1, 0)
ax.imshow(np.ones_like(occ), extent=ext, cmap=V.binary_cmap("#f7f4ee"), vmin=0, vmax=1, zorder=0)
ax.imshow(built, extent=ext, cmap=V.binary_cmap("#bdb5a8"), interpolation="nearest", zorder=1)
ax.imshow(np.where((occ >= C.JRC_PERMANENT_OCCURRENCE) & (occ <= 100) | (wc == 80), 1, 0), extent=ext, cmap=V.binary_cmap(V.WATER_PERM), interpolation="nearest", zorder=2)
V.fade_outside(ax, st, bounds)
lg.boundary.plot(ax=ax, color="#555", lw=0.5, zorder=5)
st.boundary.plot(ax=ax, color="black", lw=1.2, zorder=6)
foot.boundary.plot(ax=ax, color="#d95f02", lw=1.5, ls="--", zorder=7)
# Large LGAs are labelled by name, small (dense urban) LGAs by number with a key
lg_sorted = lg.assign(area=lg.to_crs(C.CRS_EQUAL_AREA).area / 1e6).sort_values("area", ascending=False).reset_index(drop=True)
key = []
for _, r in lg_sorted.iterrows():
    p_ = r.geometry.representative_point()
    if r["area"] >= 150:
        lab = r["shapeName"]
    else:
        key.append(r["shapeName"]); lab = str(len(key))
    ax.text(p_.x, p_.y, lab, fontsize=6.5 if r["area"] >= 150 else 6, ha="center", va="center", zorder=8, color="#111",
            fontweight="bold" if r["area"] < 150 else "normal",
            bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.7))
items_ = [f"{i+1} {n}" for i, n in enumerate(key)]
lines_ = ["; ".join(items_[i:i + 5]) for i in range(0, len(items_), 5)]
fig.text(0.56, 0.205, "Numbered LGAs:\n" + "\n".join(lines_), fontsize=7, ha="left", va="top", color="#222", linespacing=1.4)
# inset: Nigeria
adm1 = D.get_boundaries("ADM1").to_crs("EPSG:4326")
ins = ax.inset_axes([0.003, 0.50, 0.11, 0.48])
adm1.plot(ax=ins, color="#e6e2da", edgecolor="white", lw=0.3)
adm1[adm1.shapeName.str.contains("Lagos")].plot(ax=ins, color="#e8412c")
ins.set_xticks([]); ins.set_yticks([]); ins.set_xlabel(""); ins.set_ylabel("")
ins.text(0.5, 0.97, "Nigeria", transform=ins.transAxes, fontsize=6.5, ha="center", va="top")
for s_ in ins.spines.values(): s_.set_linewidth(0.6)
handles = [V.patch(V.WATER_PERM, f"Reference water (JRC GSW occurrence ≥ {C.JRC_PERMANENT_OCCURRENCE}% or WorldCover water)"),
           V.patch("#bdb5a8", "Built-up (ESA WorldCover 2021)"),
           plt.Line2D([], [], color="black", lw=1.2, label="Lagos State boundary"),
           plt.Line2D([], [], color="#555", lw=0.5, label="LGA boundary"),
           plt.Line2D([], [], color="#d95f02", lw=1.5, ls="--", label="Western edge of Sentinel-1 footprint (rel. orbit 95)"),
           V.patch("#e8412c", "Lagos State (inset)")]
V.finish_map(fig, ax, "geoBoundaries gbOpen NGA ADM1/ADM2 (GRID3, CC BY 4.0); JRC Global Surface Water v1.3, 1984–2020 (Pekel et al., 2016); "
             "ESA WorldCover 2021 v200 (CC BY 4.0); Copernicus Sentinel-1 footprint (ESA).", legend_handles=handles, ncol=2)
V.save(fig, "map01_study_area")

# %% [markdown]
# ![Map 01](../outputs/maps/map01_study_area.png)
#
# ## 6. Coverage of the analysis domain
# The descending track 95 does not cover the westernmost part of the state (part of Badagry LGA). We quantify the state area covered by valid pixels in all three selected acquisitions.

# %%
st_mask = R.rasterize_polygons(state, gb).astype(bool)
valid = np.ones(st_mask.shape, bool)
for tag in ("pre", "post", "recession"):
    p = C.DATA_INT / f"s1_{tag}_vv.tif"
    if p.exists():
        valid &= np.isfinite(R.read(p))
cov = (valid & st_mask).sum() / st_mask.sum()
print(f"Share of Lagos State grid cells with valid SAR data in all selected dates: {cov:.1%}")
lg_r = R.rasterize_polygons(lgas, gb, values=list(range(1, len(lgas) + 1)), dtype="uint8")
cov_lga = pd.DataFrame({"LGA": lgas["shapeName"],
                        "sar_coverage": [((lg_r == i + 1) & valid).sum() / max((lg_r == i + 1).sum(), 1) for i in range(len(lgas))]})
cov_lga.sort_values("sar_coverage").to_csv(C.OUT_STATS / "sar_coverage_by_lga.csv", index=False)
print(cov_lga.sort_values("sar_coverage").head(5).round(3).to_string(index=False))
del valid, st_mask, lg_r

# %% [markdown]
# **Summary of notebook 01.** The June 2026 event is selected; pre/post/recession products, coverage and the full 2026 acquisition record are saved in `outputs/statistics/`. Map 01 and the availability timeline are in `outputs/`.
