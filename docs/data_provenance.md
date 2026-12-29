# Data provenance and execution record

This document records where the Sentinel-1 data came from, what form they were in, which code turned them into results, and what has and has not been verified. It was written from the files, raster metadata, scripts and the recorded command history of the working session. It was not written from the README.

## 1. Summary

* **Source.** Microsoft Planetary Computer, STAC API `https://planetarycomputer.microsoft.com/api/stac/v1`, collection **`sentinel-1-rtc`**. Access was anonymous; asset URLs are signed by the `planetary-computer` package and expire after about one hour.
* **Product.** Sentinel-1 RTC γ⁰ (radiometrically terrain-corrected gamma-nought, linear power, 10 m pixels, UTM). The data provider derived it from Copernicus Sentinel-1 IW **GRD** scenes. The calibration, noise removal, terrain flattening and orthorectification were done by the provider, **not in this project**.
* **Access mode.** Remote. The provider's cloud-optimised GeoTIFFs (COGs) were read over HTTPS with `odc-stac`, windowed onto the analysis grid, and written to local float32 GeoTIFF caches in `data/intermediate/`. **No original GRD products (`.SAFE`/`.zip`) were downloaded or processed** at any point, and none exist on the machine used.
* **Google Earth Engine was not executed.** `gee/flood_mapping_gee.py` is an optional, unexecuted alternative. No Earth Engine credentials existed in the working environment, and no reported number comes from Earth Engine.
* **Verification.** Today's remote data were compared pixel by pixel with all nine cached Sentinel-1 rasters in three 512 × 512 windows each (§6). All 27 windows were identical.

## 2. Three tiers of data

| Tier | What it is | Where | In the repository? |
|---|---|---|---|
| **1. Remote source** | Provider-processed RTC γ⁰ COGs (VV, VH) for the STAC items in §3 | Planetary Computer Azure blob storage (`sentinel1euwestrtc.blob.core.windows.net/sentinel1-grd-rtc/…`) | No (remote only) |
| **2. Cached imagery** | Tier 1 pixels on the analysis grid, unchanged in value except that γ⁰ ≤ 0 and NoData (−32768) are set to NaN; the dry-season median is the per-pixel median of eight such scenes | `data/intermediate/s1_{pre,post,recession,prealt}_{vv,vh}.tif`, `data/intermediate/dry_median_vv.tif` (about 195 MB each) | No (git-ignored; re-created by `scripts/fetch_sentinel1.py`) |
| **3. Derived outputs** | Everything computed by this project from tier 2 | `data/intermediate/*_db.tif`, `s1_change_vv_db.tif` (Lee-filtered dB, change); `data/processed/*` (flood rasters and vectors); `outputs/` (maps, figures, statistics) | Small rasters/vectors and all outputs: yes. Large intermediates: no |

## 3. Sentinel-1 provenance table

All rows: source Microsoft Planetary Computer, collection `sentinel-1-rtc`, instrument mode IW, source product type GRD, polarisations VV+VH, descending orbit, relative orbit 95, native resolution about 20 m (range) × 22 m (azimuth), pixel spacing 10 m, product ENL 4.4, CRS EPSG:32631. Processing level: **RTC γ⁰, provider-processed from GRD, linear power**. Metadata were read from the live STAC items (`outputs/statistics/sentinel1_provenance.csv`, written by `scripts/verify_provenance.py`).

| Role | STAC item (product) ID | Platform | Acquired (UTC) | Absolute orbit | Cached file |
|---|---|---|---|---|---|
| Pre-event (primary baseline) | `S1D_IW_GRDH_1SDV_20260618T052918_20260618T052940_003286_005C0A_rtc` | Sentinel-1D | 2026-06-18 05:29:29 | 3286 | `s1_pre_{vv,vh}.tif` |
| Post-event (analysis image) | `S1D_IW_GRDH_1SDV_20260630T052917_20260630T052946_003461_0061CA_rtc` | Sentinel-1D | 2026-06-30 05:29:31 | 3461 | `s1_post_{vv,vh}.tif` |
| Recession check | `S1D_IW_GRDH_1SDV_20260712T052918_20260712T052947_003636_0067B4_rtc` | Sentinel-1D | 2026-07-12 05:29:32 | 3636 | `s1_recession_{vv,vh}.tif` |
| Alternative pre-event baseline | `S1A_IW_GRDH_1SDV_20260623T052957_20260623T053026_065092_083464_rtc` | Sentinel-1A | 2026-06-23 05:30:12 | 65092 | `s1_prealt_{vv,vh}.tif` |
| Dry-season median, member 1 | `S1A_IW_GRDH_1SDV_20251201T053006_20251201T053035_062117_07C5F6_rtc` | Sentinel-1A | 2025-12-01 05:30:21 | 62117 | `dry_median_vv.tif` (VV only) |
| member 2 | `S1A_IW_GRDH_1SDV_20251213T053005_20251213T053034_062292_07CCCD_rtc` | Sentinel-1A | 2025-12-13 05:30:20 | 62292 | 〃 |
| member 3 | `S1A_IW_GRDH_1SDV_20251225T053004_20251225T053033_062467_07D394_rtc` | Sentinel-1A | 2025-12-25 05:30:18 | 62467 | 〃 |
| member 4 | `S1A_IW_GRDH_1SDV_20260106T053003_20260106T053032_062642_07DA5A_rtc` | Sentinel-1A | 2026-01-06 05:30:17 | 62642 | 〃 |
| member 5 | `S1A_IW_GRDH_1SDV_20260118T053002_20260118T053031_062817_07E115_rtc` | Sentinel-1A | 2026-01-18 05:30:16 | 62817 | 〃 |
| member 6 | `S1A_IW_GRDH_1SDV_20260130T053001_20260130T053030_062992_07E75C_rtc` | Sentinel-1A | 2026-01-30 05:30:16 | 62992 | 〃 |
| member 7 | `S1A_IW_GRDH_1SDV_20260211T053000_20260211T053029_063167_07EDE4_rtc` | Sentinel-1A | 2026-02-11 05:30:15 | 63167 | 〃 |
| member 8 | `S1A_IW_GRDH_1SDV_20260223T053000_20260223T053029_063342_07F48B_rtc` | Sentinel-1A | 2026-02-23 05:30:14 | 63342 | 〃 |

The STAC item IDs are the GRD product names with an `_rtc` suffix. They identify the GRD scene that the provider processed. The project itself never held those GRD files.

Where the IDs are recorded:
* in the `items` tag of each single-date cached GeoTIFF;
* in `data/intermediate/s1_download_log.json`;
* in `outputs/statistics/sentinel1_selected_acquisitions.csv` and `sentinel1_dry_baseline_acquisitions.csv`, which notebook 01 writes from live STAC queries.

## 4. Grid, CRS, NoData and alignment

| Property | Value |
|---|---|
| CRS | WGS 84 / UTM zone 31N, EPSG:32631 (the native CRS of the RTC product over Lagos) |
| Pixel spacing | 10 m × 10 m (the product's pixel spacing; native radar resolution is coarser, about 20 × 22 m) |
| Grid | 18,507 columns × 3,699 rows; upper-left corner x = 466,490 m, y = 740,850 m (`src/data_acquisition.get_geobox`) |
| Alignment | Every remote asset's origin is offset from the grid origin by a whole number of 10 m pixels (checked for all 12 items, `grid_offset_integer` in `provenance_verification.csv`). `odc-stac` loading with nearest-neighbour therefore copies pixels without resampling. This is confirmed by the exact pixel equality in §6 |
| NoData, remote | −32768 (float32 COG) |
| NoData, cached and dB rasters | NaN. γ⁰ ≤ 0 and −32768 are converted to NaN (`load_sentinel1_date`, `load_sentinel1_composite`) |
| NoData, derived uint8 rasters | 255 = outside the analysis domain |
| Analysis domain | Lagos State ∩ valid pre-event ∩ valid post-event pixels: 3,432.9 km², 91.2 % of the State |
| Ancillary layers on the same grid | Copernicus DEM GLO-30 (bilinear); JRC Global Surface Water **v1.3, 1984–2020** (item `0E_10Nv1_3_2020`, nearest); ESA WorldCover 2021 v200 (nearest). See `data/intermediate/ancillary_log.json` |

## 5. Retrieval and processing commands

### 5.1 Commands (current repository)

```bash
python scripts/fetch_sentinel1.py      # tier 1 -> tier 2 (Sentinel-1 caches + s1_download_log.json)
python scripts/fetch_ancillary.py      # DEM, JRC GSW, WorldCover, WorldPop, buildings, OSM
python scripts/build_notebooks.py 01 02 03 04 05   # tier 2 -> tier 3 (all maps, figures, statistics)
python scripts/verify_provenance.py    # re-query STAC and compare caches with the remote COGs
python -m pytest -q tests              # 57 software unit tests (24 core + 33 retrieval; synthetic data, simulated failures)
python scripts/make_workflow_diagram.py
python scripts/build_report.py docs/research_report.md reports/final_report.pdf
```

| Code | Role |
|---|---|
| `src/data_acquisition.py`: `search_sentinel1`, `load_stac_raster`, `load_sentinel1_date`, `load_sentinel1_composite` | STAC search (relative orbit 95), signed-URL loading with `odc.stac.load`, masking γ⁰ ≤ 0, dry-season median |
| `scripts/fetch_sentinel1.py` | Writes the tier-2 caches and the download log; skips files that already exist |
| `notebooks/src/02_sentinel1_preprocessing.py` | Lee 5 × 5 filter (linear power), conversion to dB, ΔVV |
| `notebooks/src/03_flood_extent_extraction.py` | Thresholds, change-detection rule, sensitivity, flood rasters |
| `notebooks/src/04_*.py`, `05_*.py` | Exposure, terrain, validation design and maps |

### 5.2 Execution history of the Sentinel-1 caches (28 December 2026)

The history below was reconstructed from the recorded command log of the working session (a Claude Code session transcript, kept outside the repository) and from file modification times. File times are local (WAT = UTC+1); command times are UTC.

| Time (UTC) | Command | Result |
|---|---|---|
| 10:58:01 | `python scripts/fetch_sentinel1.py` | **Failed**: a PostGIS `proj.db` on the machine conflicted with rasterio's PROJ. Fixed by `src/__init__.py`, which points PROJ at rasterio's bundled database |
| 10:58:15 | `python scripts/fetch_sentinel1.py` (background) | Wrote `s1_pre_*` (11:04–11:05), `s1_post_*` (11:11–11:13), `s1_recession_*` (11:18). Then **crashed** in the dry-season composite (`'DataArray' object has no attribute 'rio'`). Run time 20 min |
| 11:19:35 | `fetch_sentinel1.py` rewritten to cache and log; `rioxarray` import added; script re-run (background) | Reported pre/post/recession as cached. The composite, then computed for VV and VH, wrote **`dry_median_vv.tif` at 11:51:28**. The VH median then **failed** on expired signed URLs and an unreadable block (`_TIFFPartialReadStripArray`) |
| 12:00:58–12:07:20 | One-off inline Python command: `D.load_sentinel1_date(C.PRE_ALT_DATE)` followed by `R.write(...)` for VV and VH | Wrote **`s1_prealt_vv.tif` (12:06:46) and `s1_prealt_vh.tif` (12:07:18)** with `date` and `items` tags. Printed item `S1A_…_065092_083464_rtc`, valid fraction 0.8057 |
| 12:07:51 | Partial `dry_median_vh.tif` deleted; composite function changed to VV only with re-signed URLs; `fetch_sentinel1.py` re-run | All four single-date pairs reported as cached; `dry_median_vv.tif` already existed and was **not recomputed**; the log was written at 12:08:20 with the dry-season item list from a fresh STAC query |
| 12:09–12:20 | Notebook 02 | Wrote the Lee-filtered dB rasters and `s1_change_vv_db.tif` |
| started before 14:58, finished during notebook 01 (exact times not logged) | `python scripts/verify_provenance.py` | Remote comparison: 27 of 27 windows identical |
| 14:58–15:29 | `python scripts/build_notebooks.py 01 02 03 04 05` (v1.1 corrections) | Notebook 02 re-wrote all ten dB rasters **byte-identical** (MD5) to the 12:09–12:20 versions. Flood statistics unchanged; flood raster pixels unchanged (61,164 px) |
| 15:31–15:49 | `python scripts/build_notebooks.py 03 04 05` | Map titles revised; no change to statistics |

**Reconciliation of `prealt` and `dry_median_vv.tif`.**

* **`s1_prealt_*`.** These were written by a direct call to the same loading function that `fetch_sentinel1.py` uses, not by the script itself. The script was extended at 11:26 UTC to include `prealt`; it then found the files and logged them as cached. The `items` tag, the log entry and the live STAC metadata all name the same item. The pixels equal the remote COG (§6).
* **`dry_median_vv.tif`, version of the code.** It was produced by an **earlier version** of `load_sentinel1_composite` (VV and VH in one pass, without re-signing URLs). The repository now contains the later VV-only version. The median rule (mask γ⁰ ≤ 0, per-pixel median ignoring NaN) is the same in both.
* **`dry_median_vv.tif`, missing tags and item list.** The file has no `items` tag. Its item list in `s1_download_log.json` comes from a STAC query made 17 minutes after the median was written, not from the run that built it. To close that gap, `scripts/verify_provenance.py` re-read the eight listed scenes and recomputed their median in three windows. It matched the stored file exactly (§6), so the stored median is consistent with those eight scenes.
* **What cannot be recovered.** There is no separate log of the HTTP requests or of the exact signed URLs used, and no checksum of the remote files at download time. The history above is the complete record available.

### 5.3 Retrieval approach for the dry-season composite (v1.2)

A fresh-clone test failed here with `RasterioIOError: Read failed` / `_TIFFPartialReadStripArray: Cannot read offset/size for strile` while reading remote COGs. This message says only that GDAL could not read a COG's tile-offset table through HTTP range requests. From the error alone the cause cannot be told apart between a truncated response, throttling or network instability, and an expired signed URL, so the code covers all three.

| Measure | Where |
|---|---|
| Fresh STAC resolution (new signature) on every attempt | `resolve_item`, `fetch_scene_crop` |
| Bounded retries (5), exponential backoff with jitter, capped at 60 s | `retrieval.retry_call` |
| Fixed list of the eight intended scenes; mismatch stops the run | `config.DRY_BASELINE_ITEMS`, `check_expected_scenes` |
| Each scene read and cached on its own as an analysis-grid crop (`data/raw/s1_rtc_crops/`); all scenes are attempted; any failure aborts before a composite is written | `fetch_scene_crop`, `acquire_all` |
| Median computed from the local crops: NaN-aware, `value > 0`, nearest neighbour, same grid | `median_of_crops` |
| `.part` file plus atomic rename after a re-open check; stale `.part` removed at start | `retrieval.atomic_output`, `raster_io.write` |
| Scene ids in the GeoTIFF tag and in `dry_median_vv.provenance.json` (sizes, sha256, redacted URLs) | `load_sentinel1_composite` |
| No SAS tokens in logs or error messages, including third-party log lines (odc-loader logs full signed URLs itself; a global log-record filter strips them) | `retrieval.redact_url`, `redact_text`, `install_log_redaction` |
| Fallback `mode="full"`: download each full provider RTC COG (about 2 GB per scene and band), resume and verify | `download_scene_band` |

None of this changes the product (provider RTC γ⁰, no original GRD), the grid, the mask or the statistic. The flood methodology, thresholds and results are untouched. Tests: `tests/test_retrieval.py`. They use simulated failures only, not real network faults.

**Equivalence check (28 December 2026).** The new code path was run into a scratch folder and produced all eight scenes in 20 min, with every first attempt succeeding. The resulting median was compared with the `dry_median_vv.tif` used for the published results: same grid and CRS, 55,203,060 valid pixels compared, 0 mask mismatches, 0 differing pixels (max |Δ| = 0). The real failure (strile read) did not recur in that run, so the retry path itself was tested only with simulated faults, not with the original fault. The cached composite in `data/intermediate` was not rewritten, so it carries no embedded scene list. `fetch_sentinel1.py` then falls back to the intended list in `config.DRY_BASELINE_ITEMS`; a fresh clone writes the list and the provenance JSON.

## 6. Verification against the remote source

`scripts/verify_provenance.py` (run on 28 December 2026, output `outputs/statistics/provenance_verification.csv`):

| Cached file | Windows | Pixels compared | NoData-mask mismatches | Max \|difference\| | Identical |
|---|---|---|---|---|---|
| `s1_pre_vv.tif`, `s1_pre_vh.tif` | 3 + 3 | 786,432 each | 0 | 0.0 | yes |
| `s1_post_vv.tif`, `s1_post_vh.tif` | 3 + 3 | 786,432 each | 0 | 0.0 | yes |
| `s1_recession_vv.tif`, `s1_recession_vh.tif` | 3 + 3 | 786,432 each | 0 | 0.0 | yes |
| `s1_prealt_vv.tif`, `s1_prealt_vh.tif` | 3 + 3 | 786,432 each | 0 | 0.0 | yes |
| `dry_median_vv.tif` (median recomputed from 8 remote scenes) | 3 | 786,432 | 0 | 0.0 | yes |

**What this shows.** The cached rasters equal what Planetary Computer serves today for the recorded item IDs, in the sampled windows. The item metadata (platform, time, orbit, mode, polarisation) are the provider's catalogue records.

**What it does not show.**
* The check covers 3 × 262,144 pixels per raster, not every pixel.
* It does not compare the RTC product with ESA, Copernicus Data Space or ASF copies of the original GRD scenes.
* It does not test the provider's RTC processing.

Two further checks were made during the audit:
* The flood map re-derives bit-for-bit (0 differing pixels) from the cached dB rasters when the unrounded thresholds in `flood_summary.json` are used.
* The Lee filter was re-implemented independently in a 600 × 600 window and agreed to within 4 × 10⁻⁶ dB.

## 7. Google Earth Engine

`gee/flood_mapping_gee.py` implements a simplified version of the change-detection rule on the Earth Engine collection `COPERNICUS/S1_GRD` (σ⁰, dB) with `JRC/GSW1_4`. It was written because the original brief asked for Earth Engine scripts in case authentication was needed. It was **never executed**:
* there was no `~/.config/earthengine` credential;
* no Earth Engine environment variables were set;
* no module in `src/`, `scripts/` or `notebooks/src/` imports `ee`.

It is an optional, unexecuted alternative, kept for anyone who wants an independent cross-check on a different product (σ⁰ from GRD rather than provider RTC γ⁰). Its results would not be numerically identical to this study's.

## 8. Reproducibility status

| Claim | Status |
|---|---|
| Sentinel-1 caches equal the remote source for the recorded IDs | **Verified in sampled windows** (§6): 27 of 27 identical on 28 December 2026 (original copy) and 29 December 2026 (fresh clone); three 512 × 512 windows per raster, not every pixel |
| Notebooks 01–05 run from the cached tier-2 data and regenerate all maps and statistics | **Demonstrated** on 28 December 2026 in the original working copy and on 29 December 2026 in the fresh-clone working copy |
| Flood map re-derives exactly from the cached dB rasters | **Demonstrated** (audit re-derivation, 0 differing pixels) |
| `pip install -r requirements.txt` resolves in a fresh virtual environment | Resolution checked (`pip install --dry-run`), full install not run |
| `scripts/run_all.py` completes in a fresh clone | **Completed on 29 December 2026** in a fresh clone on the author's machine: data access, provenance verification (27 of 27 windows identical), notebooks 01–05, 57 tests passed, workflow diagram and PDF. Two earlier attempts in that clone failed (strile read in the dry-season composite; read timeout in the building download), which led to the retrieval changes in §5.3. Their downloads were kept, so some inputs were cached when the completing run started. The run used the author's existing Python installation. In that clone, the five Sentinel-1 VV inputs were pixel-identical to the original working copy and the exposure statistics were unchanged; only the total OSM network length differed (17,048.6 km on 29 December against 17,047.3 km on 28 December) because OSM is edited continuously |
| Full clean-room reproduction (empty cache, new environment, different machine, one uninterrupted run) | **Not demonstrated** |
| Exact re-download in future | Depends on Planetary Computer keeping the items and the RTC processing version unchanged; OSM and building footprints change over time |
