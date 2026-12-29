# Sentinel-1 SAR-Based Surface-Water Change Detection and Spatial Exposure Assessment During the June 2026 Lagos Flood Event

*An open Earth Observation workflow for detecting new open surface water, assessing spatial exposure and documenting uncertainty*

**Oryina Emmanuel Agber**, Lagos, Nigeria<br>
Research interests: Geospatial Development, Earth Observation, Remote Sensing, Environmental Monitoring and Geospatial AI

Version 1.2.0, 29 December 2026. Independent research project; this report has **not** been peer-reviewed or independently scientifically validated.

> **Revision note (v1.1.0).** This version corrects the following points in v1.0.0, following an independent technical audit:
> * The "0.5 h from the flood peak" timing was removed. It came from an assumed peak hour.
> * The JRC Global Surface Water version is v1.3 (1984–2020), not v1.4 (1984–2021).
> * Spatial agreement between alternative maps is now reported as the Jaccard index. v1.0.0 reported a one-sided share under a mislabelled caption.
> * Building and road exposure is now given with positional and definitional ranges.
> * The urban non-detection is reframed as an observation with candidate explanations.
> * The Sentinel-1 data provenance is stated precisely (§6.2 and [`data_provenance.md`](data_provenance.md)).
> * Reproducibility claims are limited to what was actually demonstrated.
>
> The flood map, its area and the population figures are unchanged.
>
> **Revision note (v1.2.0).** This version changes no result, data set or method. It covers the following:
> * More robust data retrieval code (retries, resumable downloads, scene accounting; §18.2).
> * Updated test counts (§13.6) and an evidence-based reproducibility status, including a fresh-clone pipeline run with partly cached inputs (§18.4).
> * Corrections against the repository outputs: road-class ranking and LGA ordering (§12.5), and the validity of signed URLs (§18.3).
> * Consistent spatial-overlap wording.
> * A verified reference list: two previously unused references are now cited; the author list of Ndujihe et al. (2026) is complete; the Copernicus DEM entry follows its DOI record; and sources were added for the flood-frequency statement, the Sentinel-1D launch date and the WorldCover accuracy.
> * Maps 07–09 renumbered so that maps appear in order, with clearer terminology, legends and text size in Maps 06–09, Figure 11 and Figure 17.

---

## 1. Abstract

Lagos floods almost every rainy season, yet independent, spatially explicit records of individual flood events are scarce. This study used Sentinel-1 synthetic aperture radar (SAR) change detection to map the new open surface water present at one moment during the 28 June – 1 July 2026 Lagos flood. It then assessed which buildings, roads and modelled population coincided with that water.

Three documented flood events (July 2021, August 2025 and June–July 2026) were screened against the Sentinel-1 archive. The 2026 event was selected because a Sentinel-1D image (descending relative orbit 95) was acquired at 05:29 UTC (06:29 WAT) on 30 June 2026, the day the press reported as the worst day of flooding. A same-sensor, same-geometry image from 18 June 2026 served as the baseline. The hour of the flood peak is not known.

The imagery is the provider-processed radiometrically terrain-corrected (RTC) γ⁰ product that Microsoft Planetary Computer derives from Sentinel-1 GRD scenes (collection `sentinel-1-rtc`). It was accessed remotely, and this study did not process the original GRD products itself. The γ⁰ data were Lee-filtered and thresholded with a split-based Otsu procedure. New open water was extracted with a rule requiring water after the event, no water before, and a VV decrease of more than 3 dB. Reference water (JRC GSW v1.3 occurrence ≥ 80 % or ESA WorldCover water), slopes > 5° and patches < 800 m² were excluded.

Within the 3,433 km² of Lagos State covered by the swath (91.2 %), the method mapped **6.1 km²** of new open water in 1,770 patches. A 20-configuration threshold grid gave 3.2–9.6 km². The location of the mapped water depends strongly on the baseline image. A 23 June Sentinel-1A baseline gives a similar total (5.7 km²), but its spatial agreement with the primary map is low (Jaccard index 0.21). The mapped water lay mainly on wetland and peri-urban land in Epe, Ibeju-Lekki and Ikorodu, with 1.4 % on built-up land.

The mapped extent spatially coincided with:
* 1,139 people (areal-weighted; 190–10,555 depending on the aggregation rule; WorldPop 2025 model);
* 109 building footprints, ranging from 92 to 165 if the flood edges shift by 20 m and rising to 370 with a 20 m buffer;
* 4.8 km of OSM road, ranging from 2.35 to 5.39 km under the same 20 m shifts and rising to 16.7 km with a 20 m buffer.

These are spatial overlaps, not confirmed impacts. No contemporaneous independent flood reference exists, so flood-map accuracy is not quantified.

Almost no new open water was mapped near the urban locations named in press reports. This is recorded as an observation. Plausible explanations include the known limits of C-band SAR in dense built-up areas and the timing of the single overpass. The study cannot distinguish between these explanations.

**Keywords:** Sentinel-1; SAR; RTC; change detection; split-based Otsu; exposure; Lagos; urban flooding; uncertainty

---

## 2. Introduction

Floods are the most common type of disaster recorded worldwide, accounting for 44 % of the disaster events recorded in 2000–2019 (Centre for Research on the Epidemiology of Disasters & United Nations Office for Disaster Risk Reduction [CRED & UNDRR], 2020). Satellite observations indicate that the share of the global population exposed to floods grew between 2000 and 2015 (Tellman et al., 2021). Exposure is a particular concern in low-lying, rapidly urbanising coastal cities, where rainfall extremes, tidal and lagoon water levels, land reclamation, informal settlement and insufficient drainage interact. Lagos, Nigeria, combines all of these factors. It is built around the Lagos Lagoon and Lekki Lagoon, on barrier islands and reclaimed wetlands, and much of the state lies only a few metres above sea level. The vulnerability of poor coastal communities in Lagos to recurrent flooding is well documented (Adelekan, 2010).

Event-specific flood maps support emergency response, damage estimation, drainage planning and model calibration. Field observation is incomplete. Optical satellites are usually blinded by the cloud cover that accompanies tropical rainfall. Synthetic aperture radar operates through cloud, day and night. Calm open water reflects the radar pulse away from the sensor and appears dark, so flooded open land can be separated from dry land (Schumann & Moller, 2015). The Copernicus Sentinel-1 mission (Torres et al., 2012) provides free C-band SAR imagery with a nominal 12-day repeat per satellite. Sentinel-1D, launched on 4 November 2025 (European Space Agency, 2025), acquired the three same-geometry images used as the primary pre-, post- and recession images in this study.

This project builds a transparent SAR surface-water change-detection workflow for Lagos and applies it to a real, documented event. It aims to be explicit about what a single radar snapshot can and cannot show in a dense, wet, coastal city. It is a retrospective research exercise, **not** an operational flood-warning or flood-risk product.

## 3. Background and research problem

### 3.1 SAR flood mapping

The dominant operational approach to SAR flood mapping thresholds backscatter (σ⁰ or γ⁰) to separate dark water from brighter land. It is often combined with change detection against a pre-event image, which removes permanently dark surfaces such as tarmac, sand and radar shadow (Clement et al., 2018; Twele et al., 2016). Global Otsu (1979) thresholds fail when water is a small fraction of the image. Split-based approaches therefore select image tiles with a clearly bimodal histogram and derive the threshold from those (Chini et al., 2017; Martinis et al., 2009). Ancillary masks remove permanent water, steep slopes and implausible locations.

### 3.2 The urban problem

The literature identifies built-up areas as the hardest setting for SAR flood mapping:
* Streets narrower than a resolution cell produce mixed pixels.
* Building walls create layover and radar shadow.
* Water at the foot of a wall can *strengthen* the double-bounce return rather than darken the pixel (Mason et al., 2010).

Flooded vegetation behaves similarly through trunk–water double bounce. Wind and heavy rain roughen water surfaces and raise their backscatter, and intense convective rain cells can also attenuate C-band signals (Danklmayer et al., 2009). Interferometric coherence can detect some urban flooding (Chini et al., 2019), but it requires single-look complex data that are beyond the scope of this study.

### 3.3 Research problem

Lagos floods are reported mainly through news and social media, which name streets and neighbourhoods but do not delineate extent. The research problem is twofold:

1. What can a documented, reproducible SAR change-detection workflow detect for a specific Lagos flood?
2. What does that detected surface water spatially coincide with in terms of people, buildings and roads, and how uncertain are those figures?

Throughout, the study distinguishes **detected new open surface water at one instant** from total flood extent, from impacts, and from susceptibility or risk, which it does not model.

## 4. Research objectives and questions

**Aim.** To detect the new open surface water visible to Sentinel-1 during a documented Lagos flood, and to assess its spatial distribution, exposure and terrain context with a transparent treatment of uncertainty.

| ID | Research question | Where answered |
|---|---|---|
| RQ1 | Can Sentinel-1 SAR change detection identify new open surface water during a documented Lagos flood event, and how sensitive is the result to processing choices? | §12.1–12.3, §13 |
| RQ2 | How is the detected water distributed across Local Government Areas (LGAs) and land-cover types? | §12.4 |
| RQ3 | Which buildings, roads and modelled populations spatially coincided with the detected water, and how robust are those counts? | §12.5 |
| RQ4 | How does detected water relate to elevation, slope and proximity to permanent water? | §12.6 |
| RQ5 | What limits SAR-based surface-water mapping in a dense, coastal, tropical city such as Lagos? | §13–15 |

Objectives:
1. Select an event with a defensible pre/post image pair.
2. Implement documented preprocessing and thresholding.
3. Quantify area in an equal-area framework.
4. Compute exposure with explicit estimators and sensitivity ranges.
5. Run sensitivity analysis.
6. Produce publication-quality maps.
7. Publish the full workflow openly.

## 5. Study area

Lagos State (Figure 1) is the smallest Nigerian state by area. Its geoBoundaries ADM1 polygon covers 3,762.6 km², including lagoon surfaces (Runfola et al., 2020; GRID3 source, boundary year 2022). It is divided into 20 LGAs. The **metropolitan area**, the continuous built-up area of Ikeja, Mushin, Surulere, Lagos Island, Eti-Osa and neighbouring LGAs, is a subset of the State. Lagos State also contains largely rural and wetland LGAs such as Epe, Ibeju-Lekki and Badagry. The **State** boundary is the analysis unit, results are reported by LGA, and built-up land (ESA WorldCover 2021) represents the urban fabric.

The terrain is a coastal plain:
* barrier-beach ridges along the Atlantic;
* lagoons and creeks with mangrove and herbaceous wetland;
* low, dissected uplands rising to about 60 m in the north (Ikorodu, Epe and the Alimosho–Ifako area).

WorldPop's 2025 constrained model estimates about 13.0 million people in the State. Population estimates for Lagos vary widely between sources, and this figure is a modelled estimate.

**The event.** Press reports describe rain that began on Sunday 28 June 2026. They describe the worst flooding on Tuesday 30 June, with "torrential rainfall lasting over 12 hours" that "later subsided around 2 pm" and submerged roads and homes across Lagos (Ndujihe et al., 2026). The rains continued in parts of the state on Wednesday 1 July (Agbo, 2026). The Lagos State Government described "an extreme weather event that produced an unusually high volume of water within a short period". It also referred to flash flooding "over the last two weeks" (Vanguard, 2026). Reported locations included the Lagos–Oshodi and Abeokuta expressways, Victoria Island, Lekki, Ikoyi, Ikeja, Gbagada, Oworonsoki, Yaba and Iwaya, Oyingbo, Ojota–Maryland, Okota, Isashi, Okokomaiko and Ojo.

Two points are the author's inference rather than reported fact:
* **Dates.** The weekday-to-date mapping (Sunday = 28 June) was inferred from publication dates.
* **Rain at the overpass.** Rain was likely falling at the 06:29 WAT overpass, because the reports describe over 12 hours of rain ending around 14:00. No hourly rainfall or gauge record was available to confirm this, and the hour of the flood peak is unknown.

![Map 01](../outputs/maps/map01_study_area.png)
*Figure 1 (Map 01). Study area: Lagos State, its 20 LGAs, built-up land, reference water and the extent of the Sentinel-1 relative-orbit-95 swath. Inset: location within Nigeria.*

## 6. Data sources

### 6.1 Datasets

All data are open. Versions, licences and access details are in [`data_sources.md`](data_sources.md).

| Dataset | Version | Role |
|---|---|---|
| Sentinel-1 RTC γ⁰, provider-processed from IW GRD (Microsoft Planetary Computer, collection `sentinel-1-rtc`), accessed remotely | items in Table 2 | Surface-water change detection |
| geoBoundaries gbOpen Nigeria ADM1/ADM2 (Runfola et al., 2020) | `NGA-ADM1-27671186`, `NGA-ADM2-84004449`; GRID3, 2022 | Study area, LGA statistics |
| Copernicus DEM GLO-30 (European Space Agency & Airbus, 2022) | GLO-30 tiles as served by Planetary Computer (`cop-dem-glo-30`) | Slope mask, terrain analysis |
| JRC Global Surface Water (Pekel et al., 2016; the provider's recommended citation for v1.3) | **v1.3 (1984–2020)**, tile `0E_10Nv1_3_2020` | Reference water, historical water frequency |
| ESA WorldCover (Zanaga et al., 2022) | 2021 v200 | Reference water (class 80), land cover |
| WorldPop Global2 constrained population (WorldPop, 2025) | R2025A, 2025 | Population exposure |
| Microsoft Global ML Building Footprints (Microsoft, n.d.) | as served 28 Dec 2026 | Building exposure |
| OpenStreetMap (OpenStreetMap contributors, 2026) via OSMnx (Boeing, 2017) | snapshot 28 Dec 2026 | Road exposure |
| Sentinel-2 L2A, Landsat 8/9 C2 L2 | 25 Jun – 10 Jul 2026 | Search for optical reference |
| Press reports (Vanguard, Premium Times via AllAfrica) | 1 Jul 2026 | Event documentation, plausibility |

*Table 1. Data sources.*

### 6.2 Sentinel-1 provenance

The Sentinel-1 data are the **RTC γ⁰ product of Microsoft Planetary Computer** (Microsoft Open Source et al., 2022). The provider derived it from Copernicus Sentinel-1 IW GRD scenes, carrying out thermal and border noise removal, calibration, radiometric terrain flattening and orthorectification. This study queried the STAC catalogue anonymously and streamed the cloud-optimised GeoTIFFs over HTTPS onto the analysis grid. It cached the pixels locally as float32 GeoTIFFs and did not download or process any original GRD product.

A re-check on 28 December 2026 compared the cached files with the remote source in three 512 × 512 windows per raster. Every compared pixel was identical, for all nine cached rasters (`provenance_verification.csv`). Google Earth Engine was **not** used. The script in `gee/` is an optional alternative that was never executed. The full provenance record, including the execution history of each cached file, is in [`data_provenance.md`](data_provenance.md).

| Role | STAC item ID (`sentinel-1-rtc`) | Platform | Acquired (UTC) | Abs. orbit |
|---|---|---|---|---|
| Pre-event | `S1D_IW_GRDH_1SDV_20260618T052918_20260618T052940_003286_005C0A_rtc` | S1D | 18 Jun 2026 05:29:29 | 3286 |
| **Post-event** | `S1D_IW_GRDH_1SDV_20260630T052917_20260630T052946_003461_0061CA_rtc` | S1D | **30 Jun 2026 05:29:31** (06:29 WAT) | 3461 |
| Recession | `S1D_IW_GRDH_1SDV_20260712T052918_20260712T052947_003636_0067B4_rtc` | S1D | 12 Jul 2026 05:29:32 | 3636 |
| Alternative pre-event | `S1A_IW_GRDH_1SDV_20260623T052957_20260623T053026_065092_083464_rtc` | S1A | 23 Jun 2026 05:30:12 | 65092 |
| Dry-season baseline | VV median of 8 S1A items, 1 Dec 2025 – 23 Feb 2026 (IDs in `data_provenance.md`) | S1A | 05:30 each | 62117–63342 |

*Table 2. Sentinel-1 items. All are IW mode, VV+VH, descending, relative orbit 95. Processing level: RTC γ⁰ (provider-processed from GRD), linear power. Native resolution about 20 m (range) × 22 m (azimuth), pixel spacing 10 m, product ENL 4.4, EPSG:32631.*

## 7. Methodology

### 7.1 Workflow

![Workflow](../outputs/figures/workflow_diagram.png)

*Figure 2. Processing workflow (an interactive Mermaid version is in [`methodology.md`](methodology.md)). Generated by `scripts/make_workflow_diagram.py`.*

### 7.2 Event selection

Three events with independent documentation were screened: July 2021, August 2025 and June–July 2026. For each, all Sentinel-1 IW acquisitions over Lagos were retrieved through the STAC API. Two things were recorded for the first acquisitions from two days before the documented main flood day onwards (`outputs/statistics/event_screening.csv`):
* the number of days after the flood day on which each image was taken;
* whether a same-track pre-event image existed.

The press gives the *day* of the worst flooding, not the hour of the peak, so timing is expressed relative to that day.

| Event (documented main flood day) | First full-coverage acquisition on or after that day | Days after flood day | AOI coverage |
|---|---|---|---|
| July 2021 (16 Jul) | S1A desc. 95, 19 Jul 2021 05:30 UTC | 3 | 91 % |
| August 2025 (5 Aug) | S1A asc. 1, 8 Aug 2025 18:02 UTC | 3 | 100 % |
| **June 2026 (30 Jun)** | **S1D desc. 95, 30 Jun 2026 05:29 UTC (06:29 WAT)** | **0** | **91 %** |

*Table 3. Event screening. Pluvial urban floods in Lagos typically recede within hours to a few days, so an image three days later is likely to miss much of the surface water.*

The June 2026 event was chosen because it is the only one with an acquisition on the documented main flood day. The pre-event image is from the same satellite and orbit, 12 days earlier, so incidence angles and geometry are identical and there is no inter-sensor calibration offset. A Sentinel-1A ascending image also exists for the evening of 28 June (track 1, 19:02 WAT), the day the rain began. It was not used because the reports place the main flooding on 30 June.

### 7.3 Analysis domain, grid and resolution

All rasters were placed on one grid:
* 18,507 × 3,699 pixels at 10 m spacing;
* WGS 84 / UTM zone 31N (EPSG:32631), upper-left corner (466,490 m E, 740,850 m N);
* aligned to the RTC pixel lattice, so the radar data were copied without resampling.

The 10 m figure is the *pixel spacing*. The *native radar resolution* of IW GRD-HD is about 20 m × 22 m, so neighbouring pixels are correlated, and features narrower than about 20 m cannot be resolved.

The analysis domain is Lagos State ∩ valid pre-event pixels ∩ valid post-event pixels: **3,432.9 km², 91.2 % of the State**. The descending track covers only 24.9 % of Badagry LGA, and Badagry statistics refer to the covered part only. NoData handling: remote −32768 and γ⁰ ≤ 0 → NaN; derived uint8 rasters use 255 outside the domain.

### 7.4 Area computation

UTM is conformal, not equal-area. Each pixel's area was corrected by its UTM areal scale factor (`pyproj` `get_factors`); the correction is below 0.1 % over Lagos. Vector lengths and areas were computed in a Lambert Azimuthal Equal-Area projection centred on Lagos (`+proj=laea +lat_0=6.5 +lon_0=3.5`).

## 8. Sentinel-1 preprocessing

### 8.1 What the provider had already done

The `sentinel-1-rtc` collection is derived from Level-1 GRD by the data provider. It applies:
* thermal-noise and border-noise removal;
* radiometric calibration;
* radiometric terrain flattening to γ⁰ (Small, 2011) using the Copernicus DEM;
* orthorectification to 10 m UTM.

**These steps were not repeated, and the study does not claim them as its own.**

### 8.2 Steps applied in this study

1. **Validity masking.** Pixels with γ⁰ ≤ 0, NoData (−32768) or NaN were masked.
2. **Speckle filtering.** A Lee (1980) filter (5 × 5 window, multiplicative noise model) was applied to linear power.
   * The weight is W = clip(1 − C_u²/C_i², 0, 1), where C_i is the coefficient of variation (standard deviation divided by mean) in the local window, C_u² = 1/ENL, and ENL = 4.4 was taken from the product metadata.
   * The empirical ENL over homogeneous windows had a median of 1.6 (95th percentile 6.35). The metadata value is therefore nominal, and Lagos scenes are heterogeneous.
   * Filtering was done in the linear domain because averaging in dB biases the mean.
   * Images were processed in 512-row overlapping strips; a unit test confirms the result is identical to whole-image filtering.
3. **Conversion to decibels:** γ⁰_dB = 10·log₁₀(γ⁰).
4. **Change image:** ΔVV = VV_post,dB − VV_pre,dB, the log-ratio of linear powers.

Filtering reduced the standard deviation of state-wide VV by about 0.2–0.3 dB (Table 4) and visibly reduced speckle while preserving edges (Figure 3). Removing the filter changes the mapped area by +19 % (§13.3).

| Image | Raw mean (dB) | Filtered mean (dB) | Raw SD (dB) | Filtered SD (dB) | Median (dB) |
|---|---|---|---|---|---|
| Pre VV, 18 Jun | −8.33 | −7.98 | 6.46 | 6.23 | −6.12 |
| Post VV, 30 Jun | −7.92 | −7.57 | 6.36 | 6.13 | −6.10 |
| Pre VH | −15.20 | −14.88 | 5.50 | 5.23 | −12.92 |
| Post VH | −15.07 | −14.75 | 5.50 | 5.22 | −12.85 |
| Recession VV, 12 Jul | −8.38 | −8.03 | 6.70 | 6.47 | −6.17 |

*Table 4. Backscatter statistics over the analysis domain (`outputs/statistics/backscatter_statistics.csv`). The mean of dB values rises after filtering, because filtering is done in linear power and dB is a concave transform.*

![Speckle filter](../outputs/figures/speckle_filter_effect.png)
*Figure 3. Effect of the 5 × 5 Lee filter on the post-event VV image in a 6 × 6 km coastal window: unfiltered, filtered, and the corresponding histograms.*

![Map 02](../outputs/maps/map02_pre_event_vv.png)
*Figure 4 (Map 02). Pre-event VV γ⁰, 18 June 2026.*

![Map 03](../outputs/maps/map03_post_event_vv.png)
*Figure 5 (Map 03). Post-event VV γ⁰, 30 June 2026, 06:29 WAT, on the documented main flood day.*

## 9. Surface-water change detection

### 9.1 Split-based Otsu water thresholds

Each image and polarisation was thresholded independently:
1. Divide the domain into 256 × 256-pixel (2.56 km) tiles and keep tiles that are at least 90 % valid.
2. In each tile, compute the Otsu threshold and Ashman's D bimodality coefficient (Ashman et al., 1994). Retain tiles with D ≥ 2 and a lower-class fraction between 0.1 and 0.9.
3. Pool the 200 most bimodal tiles and compute a final Otsu threshold over [−35, 5] dB in 256 bins (Chini et al., 2017; Martinis et al., 2009).

| Layer | Threshold (dB) | Valid tiles | Tiles used | Global Otsu (dB) |
|---|---|---|---|---|
| Pre VV | −12.27 | 477 | 200 | −11.95 |
| Post VV | −12.11 | 477 | 200 | −11.64 |
| Pre VH | −18.36 | 477 | 200 | −18.20 |
| Post VH | −18.20 | 477 | 200 | −18.05 |
| Recession VV | −12.58 | 477 | 200 | −12.27 |
| Dry-season VV | −12.73 | 477 | 200 | −12.42 |

*Table 5. Water thresholds (`otsu_thresholds.csv`; values rounded to 0.01 dB, while the processing uses the unrounded values in `flood_summary.json`).*

### 9.2 Change-detection rule

```
new_water = (VV_post < T_post) ∧ (VV_pre ≥ T_pre) ∧ (ΔVV < −3 dB)
            ∧ ¬reference_water ∧ (slope ≤ 5°) ∧ (connected patch ≥ 8 pixels, 8-connectivity)
reference_water = (JRC GSW v1.3 occurrence ≥ 80 %) ∨ (ESA WorldCover 2021 class 80)
```

Parameter justification and sensitivity tests:

| Parameter | Value | Why | Tested |
|---|---|---|---|
| Change threshold | ΔVV < −3 dB | A halving of backscattered power. It lies outside the background change between the dates: state-wide median ΔVV +0.27 dB, IQR −0.85 to +1.47 dB. Only 4.4 % of pixels darkened by more than 3 dB, and 9.2 % brightened by more than 3 dB, consistent with wet soils | −2 to −5 dB (§13.3) |
| Water thresholds | split-based Otsu per image | Unsupervised, image-specific | ±1 dB offsets; a single common threshold |
| Permanent-water masking | JRC v1.3 ≥ 80 % or WorldCover water | Prevents state changes of existing water bodies being counted (§9.3) | JRC ≥ 50 %, ≥ 95 %, JRC only, none |
| Slope | ≤ 5° | Radar shadow; ponding implausible on slopes | ≤ 2°, ≤ 10°, none |
| Minimum patch size | 8 px = 800 m² | Removes residual speckle; about two native resolution cells | 1, 25, 100 px |
| Speckle filter | Lee 5 × 5 | Noise reduction while keeping small water bodies | no filter |
| Polarisation | VV primary, VH check | VV has higher water–land contrast for calm water | VH map (§13.3) |

### 9.3 Iteration log: the reference-water mask

The first version (iteration 1) excluded only JRC occurrence ≥ 80 % and mapped 10.93 km².
* **Diagnostic finding.** A diagnostic of that output (`iteration1_diagnosis_jrc_only_mask.csv`) showed that 4.68 km² (43 %) lay on surfaces classed by WorldCover as permanent water, mainly lagoon margins.
* **Signature.** These pixels had a median **pre-event** VV of −9.45 dB, far too bright for calm water and consistent with wind roughening or floating vegetation. They became dark on 30 June and 84 % were still dark on 12 July. They record a change in the surface state of existing water bodies, not new water on land.
* **Correction.** The final version therefore adds WorldCover class 80 to the reference-water mask. The decision rests only on this physical signature; no flood reference data were used. Iteration 1 is kept as a sensitivity case.

### 9.4 Attribution and persistence

Each mapped pixel was classified by:
* **historical water frequency**: JRC v1.3 occurrence = 0 (never observed as water 1984–2020) versus > 0 (seasonal or intermittent water);
* **persistence**: still water on 12 July (thresholded with that image's own Otsu value) versus drained.

Transient water on never-water land is the strongest evidence of event-related water. Persistent water on seasonal-water areas is more consistent with rainy-season filling of wetlands and floodplains, to which the event may have contributed.

![Map 04](../outputs/maps/map04_change_vv.png)
*Figure 6 (Map 04). VV backscatter change, 30 June minus 18 June 2026 (ΔVV, dB). Strong decreases are candidate new water; widespread increases are consistent with wet soil and rain on the surface.*

## 10. Spatial exposure assessment

Exposure here means **spatial overlap of an asset or modelled population with water mapped at one instant**. It does not mean damage, impact, displacement or people affected, and no impact was confirmed.

### 10.1 Population: estimators, assumptions and uncertainty

WorldPop Global2 R2025A constrained 2025 is a **modelled** surface (3 arc-seconds, about 92 m). It disaggregates projected census totals with a random-forest model and allocates people only to cells detected as built-up (Stevens et al., 2015). Nigeria's last census was in 2006, so the totals themselves are projections.

The 10 m water mask was aggregated to the WorldPop grid as the inundated fraction f of each cell, and three estimators were computed:
* **central (areal weighting):** Σ population × f. This assumes people are spread uniformly within each cell. That is unlikely, because people live in buildings while the mapped water is mostly beside them;
* **upper (any overlap):** Σ population of cells with f > 0. This counts a whole cell if one 10 m pixel is wet;
* **conservative (majority):** Σ population of cells with f ≥ 0.5.

Only cells at least 50 % inside the analysis domain were counted. The figures carry three layers of uncertainty that are not quantified:
* the model error of WorldPop itself;
* the census projection;
* the difference between night-time residence and daytime location.

They therefore indicate an order of magnitude, not a count.

### 10.2 Buildings and roads

* **Buildings (Microsoft ML footprints).** A footprint is counted as *intersecting* if any part overlaps a mapped-water polygon, and as *centroid-in-water* if its centroid pixel is mapped.
* **Roads (OSM).** Centrelines were intersected with the mapped-water polygons, and length was measured in LAEA and aggregated by functional class.
* **Polygon validity.** Mapped-water polygons are produced by raster polygonisation. 381 of 1,770 had self-touching rings and were repaired with `make_valid`, which did not change any count.

### 10.3 Sensitivity of exposure

Buildings and roads lie mostly *beside* the mapped water, so the counts depend strongly on the exact 10 m edges. Two kinds of variation were therefore tested (`exposure_sensitivity.csv`):
* **positional:** the polygons were buffered outwards by 10 m and 20 m, and shifted by 20 m in eight directions. This covers the combined geolocation tolerance of the SAR pixels, footprints and OSM centrelines;
* **definitional:** exposure was recomputed for the stable core, the VV ∧ VH layer and the two alternative-baseline maps.

## 11. Terrain analysis

Slope was computed with Horn's (1981) operator on the Copernicus DEM, bilinearly resampled to 10 m. Euclidean distance to reference water was computed at 10 m. Inundated and non-inundated **analysed land** (excluding reference water) were compared using:
* descriptive statistics;
* inundation fractions by elevation band and distance band;
* the probability of superiority A = P(X_inundated < X_not-inundated), estimated from 200,000-pixel random samples.

p-values are not reported. With millions of spatially autocorrelated pixels, any difference is "significant", and such tests say nothing about effect size. The Copernicus DEM is a surface model that includes buildings and canopy and flattens water and shorelines to about 0 m. The terrain results are therefore **descriptive associations, not causal explanations**.

## 12. Results

### 12.1 Detected new open surface water

The workflow mapped **6.12 km² of new open surface water** in 1,770 patches within the 3,432.9 km² analysis domain (Figure 7). Table 6 shows how each rule contributed.

| Step | km² |
|---|---|
| Open water post-event (VV < T_post) | 691.94 |
| Open water pre-event (VV < T_pre) | 723.94 |
| Candidates: water after ∧ not water before ∧ ΔVV < −3 dB | 24.33 |
| Removed: reference water | −15.83 |
| Removed: slope > 5° | −0.79 |
| Removed: patches < 8 px | −1.60 |
| **Final mapped new open water** | **6.12** |

*Table 6. Extraction steps (`flood_extraction_steps.csv`). There was **less** total open water on 30 June than on 18 June. A likely reason is that rain and wind roughened lagoon surfaces. This illustrates the limits of single-date water mapping during a storm.*

![Map 05](../outputs/maps/map05_flood_extent.png)
*Figure 7 (Map 05). Sentinel-1-derived new open surface water, 30 June 2026, 06:29 WAT. Colour intensity shows the share of each 50 m display cell mapped at 10 m.*

![Map 05b](../outputs/maps/map05b_flood_detail.png)
*Figure 8 (Map 05b). Detail windows at native 10 m pixel spacing:*
* *(a) Epe lagoon margin, 1.55 km² mapped;*
* *(b) Ibeju-Lekki inland, 1.00 km²;*
* *(c) Ibeju-Lekki coastal corridor, 0.40 km².*

### 12.2 Interpretation of the detail windows

Visual interpretation against pre-event optical imagery (Sentinel-2, 30 November 2024, cloud-free) suggests that the three windows differ in reliability. This is the author's qualitative reading:
* **(a) Epe.** Regular ring and grid structures on the lagoon margin, possibly fish enclosures or vegetation rings (unverified). This is the least reliable window, because changes in water state and vegetation can mimic new water.
* **(b) Ibeju-Lekki inland.** Detections in grassland clearings are plausible ponding. Rows of detections at a tank farm are likely look-alikes.
* **(c) Ibeju-Lekki coast.** Detections in drainage ditches and on sand-filled reclamation plots are plausible. Detections on the beach are likely commission errors (wet sand, swash zone).

Given these look-alikes, and the likely omission of urban and vegetated flooding elsewhere, **the 6.1 km² is an estimate of detectable open-water change. Its errors run in both directions, and it does not represent the total flooded area.**

### 12.3 Persistence and attribution

64.5 % of the mapped area was still classified as water on 12 July. The median VV on 12 July was 4.87 dB lower than on 18 June.

| Class | km² | Share |
|---|---|---|
| Never-water land, drained by 12 Jul | 1.17 | 19.1 % |
| Never-water land, still water 12 Jul | 1.85 | 30.2 % |
| Seasonal-water area, drained by 12 Jul | 1.00 | 16.4 % |
| Seasonal-water area, still water 12 Jul | 2.10 | 34.3 % |

*Table 7. Attribution of mapped water (`flood_attribution.csv`).*

About 3.0 km² lies on land never observed as water in 1984–2020, and 2.2 km² drained within 12 days. The persistent part, especially in seasonal-water areas, is consistent with rainy-season wetland filling and cannot be attributed solely to the 28 June – 1 July rainfall.

### 12.4 Distribution by LGA and land cover (RQ2)

| LGA | Analysed area (km²) | Mapped (km²) | Share of State total | Stable (≥ 15/20 configs) km² |
|---|---|---|---|---|
| Epe | 1,314.97 | 3.059 | 50.0 % | 2.157 |
| Ibeju-Lekki | 415.93 | 1.870 | 30.6 % | 0.903 |
| Ikorodu | 413.03 | 0.564 | 9.2 % | 0.381 |
| Amuwo-Odofin | 114.16 | 0.245 | 4.0 % | 0.085 |
| Badagry (24.9 % covered) | 109.19 | 0.130 | 2.1 % | 0.093 |
| Ojo | 172.46 | 0.083 | 1.4 % | 0.040 |
| Kosofe | 61.20 | 0.046 | 0.8 % | 0.018 |
| Eti-Osa | 177.93 | 0.022 | 0.4 % | 0.004 |
| Other 12 LGAs | 653.99 | 0.060 | 1.0 % | 0.018 |

*Table 8. Mapped new open water by LGA (`inundation_by_lga.csv`). The dense-core LGAs (Lagos Island, Mushin, Surulere, Agege, Shomolu, Ajeromi-Ifelodun, Ifako-Ijaye) show essentially zero.*

| WorldCover 2021 class | Mapped (km²) | Share of mapped water | Share of class mapped |
|---|---|---|---|
| Herbaceous wetland | 3.175 | 51.9 % | 3.27 % |
| Tree cover | 0.992 | 16.2 % | 0.08 % |
| Mangroves | 0.688 | 11.2 % | 0.72 % |
| Grassland | 0.679 | 11.1 % | 0.17 % |
| Bare / sparse | 0.470 | 7.7 % | 1.05 % |
| Built-up | 0.087 | 1.4 % | 0.01 % |
| Cropland | 0.029 | 0.5 % | 0.25 % |

*Table 9. Mapped new open water by land cover (`inundation_by_landcover.csv`).*

The detected water is a **peri-urban and wetland-margin pattern**: around Lekki Lagoon (Epe), in the low-lying Lekki–Ibeju corridor and on creek margins in Ikorodu. The built-up metropolitan core, where the press reported the worst flooding, has almost no detected new open water. Possible reasons are discussed in §13.4 and §14.

### 12.5 Exposure (RQ3)

| Indicator | Value |
|---|---|
| WorldPop 2025 population, Lagos State / analysis domain | 12,975,715 / 12,213,506 |
| Modelled population spatially coinciding with mapped water: central (areal-weighted) | **1,139** |
| conservative (majority cell) – upper (any overlap) | 190 – 10,555 |
| Building footprints in domain | 1,069,497 |
| Footprints intersecting mapped water | **109** (0.010 %) |
| Footprints with centroid in mapped water | 63 |
| OSM road network in domain | 17,047 km |
| Road length within mapped water | **4.81 km** (73 segments) |

*Table 10. Exposure summary (`exposure_summary.json`). All values are spatial overlaps, not confirmed impacts.*

| Variant | Buildings intersecting | Road km |
|---|---|---|
| As published (0 m) | 109 | 4.81 |
| Flood edges shifted 20 m (8 directions): min – max | 92 – 165 | 2.35 – 5.39 |
| Polygons buffered +10 m | 204 | 10.89 |
| Polygons buffered +20 m | 370 | 16.74 |

*Table 11. Positional sensitivity of building and road exposure (`exposure_sensitivity.csv`).*

| Flood-map definition | km² | Population, areal-weighted (majority – any overlap) | Buildings intersecting | Road km |
|---|---|---|---|---|
| primary map | 6.12 | 1,139 (190 – 10,555) | 109 | 4.81 |
| stable core (≥ 15 of 20 threshold configurations) | 3.72 | 440 (123 – 3,878) | 37 | 1.05 |
| high-confidence VV and VH | 2.46 | 269 (64 – 2,801) | 13 | 0.49 |
| 23 June 2026 Sentinel-1A baseline | 5.73 | 1,173 (158 – 11,702) | 82 | 1.52 |
| dry-season median baseline | 14.21 | 2,047 (603 – 14,255) | 143 | 1.74 |

*Table 11b. Definitional sensitivity of exposure (`exposure_sensitivity.csv`). The alternative-baseline maps use their own valid-pixel domain. The two baselines give similar areas but place water differently, so the building and road counts differ markedly (82 vs 109 buildings; 1.5 vs 4.8 km of road).*

The spatial overlap is concentrated in Ibeju-Lekki: 272 modelled people (central estimate), 42 buildings and 4.01 km of road (`exposure_by_lga.csv`). By modelled population, Lagos Mainland follows (211 people, 21 buildings), then Ikorodu (119) and Epe (102). Named roads crossing mapped water include (`road_exposure_top_named.csv`):
* Eleko Beach Road, 1.69 km (primary);
* Lagos Coastal Highway, 0.31 km (motorway/trunk);
* Lekki Free Trade Zone Road, 0.10 km (secondary);
* Lekki–Epe Expressway, 0.09 km.

By class (`road_exposure.csv`), local roads (residential, service and unclassified) had the largest overlap (2.28 of 14,539 km), followed by primary roads (1.69 of 594 km) and motorway/trunk roads (0.43 of 643 km).

**Reading these figures.**
* **Population.** The spread between estimators is almost two orders of magnitude. With small, fragmented patches inside 92 m cells, the estimate depends heavily on the aggregation rule.
* **Buildings and roads.** Shifting the edges by 20 m (two pixels) changes them by a factor of about two (92–165 buildings; 2.35–5.39 km). A 10 m buffer nearly doubles the building count (204) and more than doubles the road length (10.89 km), and a 20 m buffer more than triples both.
* **Interpretation.** These are indications of order of magnitude, conditional on the mapped water. They are **not** counts of people affected or assets damaged, and they say nothing about the urban flooding that the method did not map.

![Map 06](../outputs/maps/map06_infrastructure_exposure.png)
*Figure 9 (Map 06). Detected new open water overlaid on built-up land, OSM roads and building footprints (spatial overlap, not confirmed impact). Inset: Ibeju-Lekki coastal corridor at 10 m.*

![Map 07](../outputs/maps/map07_population_overlap.png)
*Figure 10 (Map 07). WorldPop 2025 population density and the modelled population overlapping the detected new open water (areal-weighted), summed on cells of about 1 km. Spatial overlap only, not people affected.*

### 12.6 Terrain and proximity (RQ4)

| Variable | Mapped median | Not-mapped median | A = P(mapped lower) |
|---|---|---|---|
| Elevation (m, EGM2008) | 0.50 | 8.35 | 0.837 |
| Slope (°) | 0.44 | 2.00 | 0.781 |
| Distance to reference water (m) | 94 | 1,401 | 0.848 |

*Table 12. Terrain comparison (`terrain_comparison.csv`). Mapped n = 61,164 pixels; not mapped n = 27.2 million.*

58.6 % of mapped water lies in the 0–2 m elevation band, where 1.6 % of analysed land was mapped, against ≤ 0.2 % in every higher band (Figure 11). 50.7 % lies within 100 m of reference water, and the mapped fraction falls steadily with distance, to almost zero beyond 5 km. These are strong **associations**. They are partly built into the method, because water near lagoons is detected more easily and the DEM sets shorelines to about 0 m. They should not be read as a calibrated susceptibility model.

![Terrain](../outputs/figures/terrain_relationships.png)
*Figure 11. (a) Elevation distributions of mapped and non-mapped land; (b) mapped share by elevation band; (c) mapped share by distance to permanent water.*

![Map 08](../outputs/maps/map08_elevation.png)
*Figure 12 (Map 08). Copernicus DEM GLO-30 elevation with the detected new open water outlined.*

![Map 09](../outputs/maps/map09_slope.png)
*Figure 13 (Map 09). Slope (Horn method) with the detected new open water outlined.*

## 13. Validation and uncertainty

### 13.1 Why no flood accuracy metrics are reported

A credible accuracy assessment needs an independent reference of flood extent, close in time to the radar overpass. None exists:
* Sentinel-2 scenes in the event window were 82–100 % cloud-covered over Lagos.
* Landsat 9 on 30 June (09:56 UTC) and on 29 June had 0 % clear land over Lagos; 7 July had 6.6 %.
* No Copernicus Emergency Management Service activation for this event was found.
* Press reports name places, not extents.

Therefore **no overall accuracy, F1 or kappa is reported for the flood map**. Computing them against a reference derived from the same SAR data, or against visual guesses, would be circular.

### 13.2 What *was* tested: the water classifier

The thresholds were tested on their ability to separate stable water from stable land:
* **Reference.** JRC v1.3 water (occurrence ≥ 90 %) versus stable land (occurrence = 0 and not water, wetland or mangrove in WorldCover).
* **Sampling.** Both classes were eroded by 3 pixels and sampled on a 500 m lattice (n = 4,339).
* **No leakage.** The thresholds are unsupervised, so there is no train/test leakage.

| Image | OA | Precision | Recall | F1 | κ |
|---|---|---|---|---|---|
| Pre VV | 0.982 | 0.991 | 0.968 | 0.979 | 0.964 |
| Post VV | 0.950 | 0.992 | 0.889 | 0.938 | 0.896 |
| Pre VH | 0.986 | 0.990 | 0.977 | 0.983 | 0.971 |
| Post VH | 0.984 | 0.987 | 0.974 | 0.981 | 0.967 |
| Dry-season VV | 0.984 | 0.976 | 0.986 | 0.981 | 0.967 |

*Table 13. Water/land classifier agreement with JRC reference samples. This tests the classifier on stable surfaces, **not** the flood map.*

The drop in post-event VV recall (0.889) shows that about 11 % of permanent water looked like land at the time of the overpass. This is consistent with rain- or wind-roughened water, a mechanism that would also hide flood water.

### 13.3 Sensitivity analysis

**Threshold grid.** The water-threshold offsets (−1 to +1 dB) were crossed with change thresholds (−2 to −5 dB) for 20 configurations. Mapped area ranged from **3.22 to 9.57 km²**. The change threshold matters much more than the water threshold. **3.72 km²** was detected in at least 15 of the 20 configurations (Figure 14).

**One-at-a-time tests** (Table 14, Figure 15). Agreement with the primary map is reported as the Jaccard index J = |A ∩ P| / |A ∪ P|, together with the share of the alternative map A that lies in the primary map P, and the share of P that lies in A.

| Factor | Setting | km² | Change vs primary | Jaccard J | Share of A in P | Share of P in A |
|---|---|---|---|---|---|---|
| Minimum patch size | 1 px (100 m²) | 7.71 | +26 % | 0.79 | 0.79 | 1.00 |
| Minimum patch size | 25 px (2,500 m²) | 4.52 | −26 % | 0.74 | 1.00 | 0.74 |
| Minimum patch size | 100 px (10,000 m²) | 2.46 | −60 % | 0.40 | 1.00 | 0.40 |
| Slope mask | ≤ 2° | 4.81 | −21 % | 0.79 | 1.00 | 0.79 |
| Slope mask | ≤ 10° | 6.62 | +8 % | 0.93 | 0.93 | 1.00 |
| Slope mask | none | 6.72 | +10 % | 0.91 | 0.91 | 1.00 |
| Reference water | JRC ≥ 50 % or WorldCover water | 5.61 | −8 % | 0.92 | 1.00 | 0.92 |
| Reference water | JRC ≥ 95 % or WorldCover water | 6.28 | +3 % | 0.97 | 0.97 | 1.00 |
| Reference water | JRC ≥ 80 % only (iteration 1) | 10.93 | +79 % | 0.56 | 0.56 | 1.00 |
| Reference water | none | 21.02 | +244 % | 0.29 | 0.29 | 1.00 |
| Water threshold | single common threshold (post Otsu applied to both dates) | 5.96 | −3 % | 0.97 | 1.00 | 0.97 |
| Speckle filter | none (raw γ⁰; own thresholds) | 7.30 | +19 % | 0.58 | 0.68 | 0.81 |
| **Pre-event baseline** | **dry-season median Dec 2025 – Feb 2026** | **14.21** | +132 % | **0.10** | 0.13 | 0.30 |
| **Pre-event baseline** | **23 June 2026 Sentinel-1A** | **5.73** | −6 % | **0.21** | 0.35 | 0.33 |

*Table 14. One-at-a-time sensitivity (`sensitivity_one_at_a_time.csv`). v1.0.0 labelled the share of P in A as "the share of the alternative map that is also in the primary map"; that caption was wrong and is corrected here.*

**Baseline sensitivity (18 June versus 23 June).** The choice of pre-event baseline is the dominant source of uncertainty in *where* water is mapped.
* **18 June (primary).** Sentinel-1D, same satellite and geometry as the post-event image, 12 days earlier.
* **23 June (alternative).** Sentinel-1A on the same relative orbit, 7 days earlier. It maps a similar total (5.7 km²), but the two maps agree poorly in location (J = 0.21). Only 33 % of the primary map is also mapped with the 23 June baseline.
* **Possible reasons.** Three explanations are plausible, and the study cannot separate them:
  1. the landscape was already changing during the wet fortnight before the event, with flash flooding reported in that period, so water present on 23 June but not 18 June is excluded by one baseline and not the other;
  2. Sentinel-1A and -1D may differ slightly in calibration and in their exact acquisition geometry;
  3. many detections lie close to the thresholds, so small radiometric differences move pixels in or out.
* **Dry-season baseline.** It more than doubles the area (14.2 km², J = 0.10), because it also counts all seasonal wetting since February.

The total is therefore more robust in order of magnitude than in the location of individual patches.

![Sensitivity grid](../outputs/figures/sensitivity_threshold_grid.png)
*Figure 14. Mapped area across 20 threshold configurations.*

![OAT](../outputs/figures/sensitivity_one_at_a_time.png)
*Figure 15. One-at-a-time sensitivity of mapped area.*

![Detection frequency](../outputs/figures/fig_detection_frequency.png)
*Figure 16. Detection frequency across the 20 configurations.*

**Polarimetric consistency.** Applying the same rule to VH gave 4.84 km². The VV and VH maps share 2.46 km² (Jaccard 0.29), and 40 % of the VV map is also detected in VH. A VV ∧ VH layer is published alongside the primary map.

### 13.4 Plausibility against press-reported locations

Twenty-three locations named as flooded in the three press reports of 1 July 2026 (Agbo, 2026; Ndujihe et al., 2026; Vanguard, 2026) were geocoded with OSM Nominatim. "Lekki", which the reports name without further detail, was geocoded as Lekki Phase 1. For each, the share of analysed land mapped as new water within 1 km and 2 km was computed (Figure 17).
* **Within 1 km.** Almost all reported urban locations have **0 %** mapped water.
* **Within 2 km.** Only Oworonsoki (on the Lagos Lagoon shore) exceeds the state-wide mean, by a factor of 1.42.

**This is an observation, not a proven explanation.** The street-level flooding reported in Ikeja, Yaba, Victoria Island, Lekki Phase 1, Gbagada, Maryland and elsewhere was not mapped. Candidate explanations, which this study cannot distinguish, are:
1. the known limits of C-band SAR in dense built-up areas: mixed pixels, layover, shadow, and double bounce that brightens rather than darkens flooded streets (§3.2);
2. the timing of the single overpass, 06:29 WAT, when street water may not yet have accumulated, or may already have drained, at some locations;
3. rain- or wind-roughened water at the overpass;
4. water too shallow or too narrow relative to the roughly 20 m native resolution and the 800 m² minimum patch;
5. some reported locations not being flooded at the overpass time.

A diagnostic of built-up pixels (`builtup_backscatter_change_diagnostic.csv`) found no difference in backscatter change between built-up land within 1 km of the reported locations and built-up land elsewhere: median ΔVV +0.89 dB versus +0.81 dB. Only 0.25 % of built-up pixels fell below the post-event water threshold at all. The radar therefore registered no systematic darkening where flooding was reported. That is consistent with explanation 1 but does not prove it.

![Plausibility](../outputs/figures/plausibility_reported_locations.png)
*Figure 17. Share of analysed land mapped as new open water within 2 km of each location named as flooded in the press reports of 1 July 2026 (Agbo, 2026; Ndujihe et al., 2026; Vanguard, 2026). Bar colour shows the built-up share within 1 km; the dashed line is the state-wide mean.*

### 13.5 Uncertainty register

A structured register of 14 uncertainty sources, with their likely effect and severity, is in `outputs/statistics/uncertainty_register.csv`. The sources rated high are:
* SAR physics in the dense urban fabric;
* the timing of the single acquisition;
* the pre-event baseline choice;
* exposure geometry (edge position);
* the population model.

Rain and wind at the overpass are rated medium-high. Pre-event wetness, flooded vegetation, the DEM, building footprints and OSM completeness are rated medium. Threshold uncertainty is quantified directly by the sensitivity analysis.

### 13.6 What the software tests do and do not show

The repository contains 57 automated unit tests, run with `pytest`, in two groups.

* **Core tests (24, `tests/test_core.py`).** These check the numerical functions **on small synthetic arrays**, for example:
  * that dB conversion round-trips;
  * that the Lee filter preserves the mean and edges;
  * that split-based Otsu recovers the threshold of a synthetic bimodal scene;
  * that the change rule, minimum patch filter, area correction, exposure estimators and polygonisation behave as specified.
* **Retrieval and failure-handling tests (33, `tests/test_retrieval.py`).** These use **simulated faults**, such as HTTP errors, truncated downloads, corrupt files, stubbed remote reads and a missing scene. They check:
  * bounded retries with backoff and fresh URL resolution;
  * resumable, verified downloads;
  * that no partial output is left after a failure;
  * that a missing or failed scene stops the composite instead of being skipped;
  * that signed-URL tokens are removed from logs.

  They use a local test server and no real network.

**Both groups are software tests. They are not validation of the flood map**, and they contain no Lagos data. The scientific evidence for the map is limited to:
* the classifier test on stable surfaces (§13.2);
* the sensitivity and consistency analyses (§13.3);
* the plausibility check (§13.4).

![Map 10](../outputs/maps/map10_final_composite.png)
*Figure 18 (Map 10). Summary composite: (a) mapped new water coloured by detection frequency across the 20 threshold configurations; (b) top 10 LGAs by mapped area; (c) pre-event land cover of mapped pixels; (d) spatial-overlap and evidence summary with positional ranges.*

## 14. Discussion

**RQ1 (detection).** Sentinel-1 change detection identified a coherent signal of new open surface water on the documented flood day. It is concentrated on low, flat land close to existing water bodies.
* **Robustness.** The total is robust in order of magnitude (a few square kilometres). The location is sensitive to the baseline image (J = 0.21 between the 18 and 23 June baselines).
* **Main methodological lesson (iteration 1).** A purely JRC-based permanent-water mask let lagoon-surface state changes through as new water, inflating the area by 79 %. Combining a long-term water-frequency product with a recent land-cover product, and inspecting the backscatter signature of what is being mapped, proved essential.

**RQ2 (distribution).** Detected water is peri-urban and wetland-margin (Epe, Ibeju-Lekki, Ikorodu), and its land-cover profile is dominated by herbaceous wetland. This matches expectations for ponding and rising water on undeveloped low land, and for where SAR can detect open water.

**RQ3 (exposure).**
* **Size.** The spatial overlap with the mapped water is small: about a thousand modelled people (central estimate), on the order of a hundred buildings and a few kilometres of road. The building and road counts vary by a factor of about two under 20 m edge shifts and by more with outward buffers (Table 11).
* **Location.** The fastest-developing corridor, Lekki–Ibeju-Lekki with its Free Trade Zone and coastal highway, accounts for most of the overlap with buildings and roads. This is a relevant planning signal, because development is advancing into low-lying land where the radar detected new water.
* **Interpretation.** These spatial overlaps **must not be read as evidence that the June 2026 flood had small impacts**. They are conditional on what the method mapped, and the urban flooding that caused most reported disruption was not mapped.

**RQ4 (terrain).** Low elevation, low slope and proximity to permanent water are each strongly associated with detected water (A = 0.78–0.85). These associations agree with the hydrology of a lagoon-fringed coastal plain. However, the method and the DEM both favour such locations, so the associations cannot be read as susceptibility coefficients.

**RQ5 (limitations).** The central observation is a **mismatch between where people reported flooding and where the radar detected new open water**.
* **What the evidence supports.** The built-up diagnostic shows no systematic darkening near reported locations. This is consistent with the documented limits of C-band SAR in dense cities.
* **What it does not support.** Timing, roughened water and the absence of flooding at the overpass time cannot be excluded with the available data.
* **How the gap could be narrowed:**
  1. interferometric coherence change, using SLC data (Chini et al., 2019);
  2. higher-resolution or X-band SAR acquired with an urban-flooding tasking;
  3. crowdsourced and social-media observations as a reference;
  4. hydrodynamic modelling of drainage-limited ponding.

**Comparison with expectations.** A few km² of detected open water, against a state area of 3,763 km², located away from the dense core, is in line with studies reporting that single-date SAR under-detects urban floods (Mason et al., 2010). This consistency does not by itself confirm the map.

## 15. Limitations

The full discussion is in [`limitations.md`](limitations.md). In summary:

1. **Physics.** Flooding in dense built-up areas, under vegetation, and on wind- or rain-roughened water is likely to be missed. Commission occurs on look-alike surfaces.
2. **Timing.** There is a single post-event snapshot at 06:29 WAT on 30 June, while rain is reported to have continued to about 14:00 WAT. It shows the state at that instant, not the maximum extent or duration. The hour of the flood peak is unknown.
3. **Baseline.** The 18 June baseline may already contain water from flash floods in the preceding fortnight. The 23 June baseline gives a similar total but low spatial agreement.
4. **Resolution.** The pixel spacing is 10 m, but the native resolution is about 20 × 22 m. Features narrower than about 20 m and patches below 800 m² are not mapped.
5. **Coverage.** About 75 % of Badagry LGA lies outside the swath.
6. **Validation.** There is no independent flood reference, so no flood accuracy metrics are given. The classifier test, sensitivity analysis and plausibility check are partial substitutes. The unit tests are software tests only.
7. **Exposure.** These are spatial overlaps, not confirmed impacts. Building and road counts are sensitive to 10–20 m edge changes. Population figures rest on a model and on a uniform-distribution assumption.
8. **Ancillary data.**
   * The DEM is a surface model with metre-scale error.
   * JRC GSW v1.3 ends in 2020 and has since been superseded by v1.4. WorldCover is from 2021; its producer reports an overall accuracy of 76.7 % for v200 (European Space Agency, n.d.).
   * WorldPop is a modelled estimate.
   * Building footprints and OSM are incomplete, especially for informal settlements; the completeness of volunteered OSM data varies from place to place (Haklay, 2010).
9. **Data provenance.** The analysis relies on the provider's RTC processing of GRD, which was not reproduced. Reproduction depends on Planetary Computer continuing to serve the same items.
10. **Scope.** This is a single-event, retrospective study of detected surface-water change. It is not a hazard, risk or probability model and **not an operational warning system**.

## 16. Conclusion

An open-source Sentinel-1 change-detection workflow was built and applied to the 28 June – 1 July 2026 Lagos flood, using provider-processed RTC γ⁰ imagery accessed remotely from Microsoft Planetary Computer. The study used a same-sensor image acquired on the documented main flood day and a documented, sensitivity-tested rule.
* **Detected water.** 6.1 km² of new open surface water (threshold range 3.2–9.6 km²; stable core 3.7 km²), mainly on low-lying wetland and peri-urban land in Epe, Ibeju-Lekki and Ikorodu.
* **Exposure.** The mapped water spatially coincided with about 1,100 modelled people (190–10,600 depending on the estimator), 109 building footprints (92–165 under 20 m shifts) and 4.8 km of road (2.35–5.39 km under the same shifts), concentrated in the Lekki–Ibeju-Lekki growth corridor. These are overlaps, not confirmed impacts.
* **Uncertainty.** The baseline image dominates the uncertainty in location: the 23 June baseline agrees with the primary map at J = 0.21.
* **Urban core.** Little or no new open water was detected near the urban locations where flooding was reported. This is recorded as an observation consistent with known limits of C-band SAR, without proof of cause.

The work shows what free SAR data can contribute to event documentation in a rapidly urbanising coastal city, and where its limits lie. It identifies coherence-based urban detection and independent ground reference as the next steps.

## 17. References

Adelekan, I. O. (2010). Vulnerability of poor urban coastal communities to flooding in Lagos, Nigeria. *Environment and Urbanization, 22*(2), 433–450. https://doi.org/10.1177/0956247810380141

Agbo, E. (2026, July 1). Lagos warns of more heavy rains, demolishes shanties. *Premium Times* (via AllAfrica). https://allafrica.com/stories/202607020086.html

Ashman, K. A., Bird, C. M., & Zepf, S. E. (1994). Detecting bimodality in astronomical datasets. *The Astronomical Journal, 108*, 2348–2361. https://doi.org/10.1086/117248

Boeing, G. (2017). OSMnx: New methods for acquiring, constructing, analyzing, and visualizing complex street networks. *Computers, Environment and Urban Systems, 65*, 126–139. https://doi.org/10.1016/j.compenvurbsys.2017.05.004

Centre for Research on the Epidemiology of Disasters & United Nations Office for Disaster Risk Reduction. (2020). *The human cost of disasters: An overview of the last 20 years (2000–2019)*. UNDRR. https://www.undrr.org/publication/human-cost-disasters-overview-last-20-years-2000-2019

Chini, M., Hostache, R., Giustarini, L., & Matgen, P. (2017). A hierarchical split-based approach for parametric thresholding of SAR images: Flood inundation as a test case. *IEEE Transactions on Geoscience and Remote Sensing, 55*(12), 6975–6988. https://doi.org/10.1109/TGRS.2017.2737664

Chini, M., Pelich, R., Pulvirenti, L., Pierdicca, N., Hostache, R., & Matgen, P. (2019). Sentinel-1 InSAR coherence to detect floodwater in urban areas: Houston and Hurricane Harvey as a test case. *Remote Sensing, 11*(2), 107. https://doi.org/10.3390/rs11020107

Clement, M. A., Kilsby, C. G., & Moore, P. (2018). Multi-temporal synthetic aperture radar flood mapping using change detection. *Journal of Flood Risk Management, 11*(2), 152–168. https://doi.org/10.1111/jfr3.12303

Danklmayer, A., Döring, B. J., Schwerdt, M., & Chandra, M. (2009). Assessment of atmospheric propagation effects in SAR images. *IEEE Transactions on Geoscience and Remote Sensing, 47*(10), 3507–3518. https://doi.org/10.1109/TGRS.2009.2022271

European Space Agency. (n.d.). *ESA WorldCover: Data access* [Web page]. Retrieved December 29, 2026, from https://esa-worldcover.org/en/data-access

European Space Agency. (2025, December 5). *ESOC shines with Sentinel-1D operations*. https://esa.int/Enabling_Support/Operations/Ground_Systems_Engineering/ESOC_celebrates_progress_in_operational_excellence_with_Sentinel-1D

European Space Agency, & Airbus. (2022). *Copernicus DEM* [Data set]. European Space Agency. https://doi.org/10.5270/ESA-c5d3d65

Haklay, M. (2010). How good is volunteered geographical information? A comparative study of OpenStreetMap and Ordnance Survey datasets. *Environment and Planning B: Planning and Design, 37*(4), 682–703. https://doi.org/10.1068/b35097

Horn, B. K. P. (1981). Hill shading and the reflectance map. *Proceedings of the IEEE, 69*(1), 14–47. https://doi.org/10.1109/PROC.1981.11918

Lee, J.-S. (1980). Digital image enhancement and noise filtering by use of local statistics. *IEEE Transactions on Pattern Analysis and Machine Intelligence, PAMI-2*(2), 165–168. https://doi.org/10.1109/TPAMI.1980.4766994

Martinis, S., Twele, A., & Voigt, S. (2009). Towards operational near real-time flood detection using a split-based automatic thresholding procedure on high resolution TerraSAR-X data. *Natural Hazards and Earth System Sciences, 9*(2), 303–314. https://doi.org/10.5194/nhess-9-303-2009

Mason, D. C., Speck, R., Devereux, B., Schumann, G. J.-P., Neal, J. C., & Bates, P. D. (2010). Flood detection in urban areas using TerraSAR-X. *IEEE Transactions on Geoscience and Remote Sensing, 48*(2), 882–894. https://doi.org/10.1109/TGRS.2009.2029236

Microsoft. (n.d.). *Global ML Building Footprints* [Data set]. Retrieved December 28, 2026, from https://github.com/microsoft/GlobalMLBuildingFootprints

Microsoft Open Source, McFarland, M., Emanuele, R., Morris, D., & Augspurger, T. (2022). *microsoft/PlanetaryComputer: October 2022* (Version 2022.10.28) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.7261897

Ndujihe, C., Akoni, O., Sessou, E., & Onodjae, E. (2026, July 1). Lagos submerged as floods sack homes, paralyse traffic, halts businesses. *Vanguard* (via AllAfrica). https://allafrica.com/stories/202607010113.html

OpenStreetMap contributors. (2026). *OpenStreetMap* [Data set; Overpass API extract, December 28, 2026]. https://www.openstreetmap.org

Otsu, N. (1979). A threshold selection method from gray-level histograms. *IEEE Transactions on Systems, Man, and Cybernetics, 9*(1), 62–66. https://doi.org/10.1109/TSMC.1979.4310076

Pekel, J.-F., Cottam, A., Gorelick, N., & Belward, A. S. (2016). High-resolution mapping of global surface water and its long-term changes. *Nature, 540*(7633), 418–422. https://doi.org/10.1038/nature20584

Runfola, D., Anderson, A., Baier, H., Crittenden, M., Dowker, E., Fuhrig, S., Goodman, S., Grimsley, G., Layko, R., Melville, G., Mulder, M., Oberman, R., Panganiban, J., Peck, A., Seitz, L., Shea, S., Slevin, H., Youngerman, R., & Hobbs, L. (2020). geoBoundaries: A global database of political administrative boundaries. *PLOS ONE, 15*(4), e0231866. https://doi.org/10.1371/journal.pone.0231866

Schumann, G. J.-P., & Moller, D. K. (2015). Microwave remote sensing of flood inundation. *Physics and Chemistry of the Earth, Parts A/B/C, 83–84*, 84–95. https://doi.org/10.1016/j.pce.2015.05.002

Small, D. (2011). Flattening gamma: Radiometric terrain correction for SAR imagery. *IEEE Transactions on Geoscience and Remote Sensing, 49*(8), 3081–3093. https://doi.org/10.1109/TGRS.2011.2120616

Stevens, F. R., Gaughan, A. E., Linard, C., & Tatem, A. J. (2015). Disaggregating census data for population mapping using random forests with remotely-sensed and ancillary data. *PLOS ONE, 10*(2), e0107042. https://doi.org/10.1371/journal.pone.0107042

Tellman, B., Sullivan, J. A., Kuhn, C., Kettner, A. J., Doyle, C. S., Brakenridge, G. R., Erickson, T. A., & Slayback, D. A. (2021). Satellite imaging reveals increased proportion of population exposed to floods. *Nature, 596*(7870), 80–86. https://doi.org/10.1038/s41586-021-03695-w

Torres, R., Snoeij, P., Geudtner, D., Bibby, D., Davidson, M., Attema, E., Potin, P., Rommen, B., Floury, N., Brown, M., Traver, I. N., Deghaye, P., Duesmann, B., Rosich, B., Miranda, N., Bruno, C., L'Abbate, M., Croci, R., Pietropaolo, A., … Rostan, F. (2012). GMES Sentinel-1 mission. *Remote Sensing of Environment, 120*, 9–24. https://doi.org/10.1016/j.rse.2011.05.028

Twele, A., Cao, W., Plank, S., & Martinis, S. (2016). Sentinel-1-based flood mapping: A fully automated processing chain. *International Journal of Remote Sensing, 37*(13), 2990–3004. https://doi.org/10.1080/01431161.2016.1192304

Vanguard. (2026, July 1). Sanwo-Olu approves dredging of 28 drainage channels. *Vanguard* (via AllAfrica). https://allafrica.com/stories/202607010115.html

WorldPop. (2025). *Global2 constrained population estimates, release R2025A* [Data set]. WorldPop, University of Southampton. https://www.worldpop.org

Zanaga, D., Van De Kerchove, R., Daems, D., De Keersmaecker, W., Brockmann, C., Kirches, G., Wevers, J., Cartus, O., Santoro, M., Fritz, S., Lesiv, M., Herold, M., Tsendbazar, N.-E., Xu, P., Ramoino, F., & Arino, O. (2022). *ESA WorldCover 10 m 2021 v200* [Data set]. Zenodo. https://doi.org/10.5281/zenodo.7254221

## 18. Appendix: Reproducibility and technical implementation

### 18.1 Software

The workflow is written in Python 3.13 with pinned dependencies (`requirements.txt`):
* NumPy, SciPy, scikit-image;
* xarray, dask, odc-stac, pystac-client, planetary-computer;
* rasterio, rioxarray, GeoPandas, Shapely, pyproj;
* OSMnx;
* Matplotlib and matplotlib-scalebar.

No machine learning is used. The problem is well served by physically interpretable thresholding, and no training reference exists.

### 18.2 Repository layout

| Path | Content |
|---|---|
| `src/config.py` | All dates, parameters, paths and CRSs |
| `src/data_acquisition.py` | STAC search, metadata tables, raster loading, per-scene dry-season crops and median, boundary/WorldPop/buildings/OSM download |
| `src/retrieval.py` | Bounded retries with backoff, fresh URL resolution, resumable verified downloads, atomic outputs, scene accounting, redaction of signed URLs |
| `src/preprocessing.py` | dB conversion, Lee filter, ENL estimation, change image |
| `src/flood_detection.py` | Otsu, Ashman's D, split-based Otsu, change-detection rule, MMU, confusion metrics, attribution |
| `src/exposure_analysis.py` | Pixel-area correction, polygonisation (with geometry repair), population/building/road exposure, zonal summaries |
| `src/terrain_analysis.py` | Horn slope, distance transform, descriptive comparison, binned fractions |
| `src/visualisation.py` | Cartographic layout (scale bar, north arrow, graticule, legends, credits) |
| `scripts/fetch_sentinel1.py`, `fetch_ancillary.py` | Remote data access and local caching |
| `scripts/verify_provenance.py` | Re-queries STAC and compares cached rasters with the remote COGs |
| `scripts/run_all.py` | Pipeline driver; completed in a fresh-clone working copy with partly cached inputs (§18.4) |
| `notebooks/01–05` | Executed analysis notebooks (generated from `notebooks/src/*.py`) |
| `tests/test_core.py`, `tests/test_retrieval.py` | 57 software unit tests (24 core on synthetic data; 33 retrieval/failure handling with simulated faults) |
| `gee/flood_mapping_gee.py` | Optional Google Earth Engine alternative (**never executed**) |
| `docs/data_provenance.md` | Data provenance and execution record |

### 18.3 Commands

```bash
python -m venv .venv && .venv\Scripts\activate      # Windows (source .venv/bin/activate on Linux/macOS)
pip install -r requirements.txt
python scripts/fetch_sentinel1.py                     # remote RTC items (Lagos window only) -> data/intermediate/ and data/raw/s1_rtc_crops/
python scripts/fetch_ancillary.py                     # DEM, JRC GSW v1.3, WorldCover, WorldPop, buildings, OSM
python scripts/build_notebooks.py 01 02 03 04 05      # all maps, figures and statistics
python scripts/verify_provenance.py                   # caches vs remote source
python -m pytest -q tests                             # 57 software tests (synthetic data, simulated failures)
python scripts/make_workflow_diagram.py
python scripts/build_report.py docs/research_report.md reports/final_report.pdf
```

Sentinel-1 data are read anonymously from Microsoft Planetary Computer, and no account is needed. Signed asset URLs are time-limited. The retrieval code resolves and signs them again on every attempt, and removes the tokens from all log output. The only random elements are fixed-seed (42) samples for the validation and terrain statistics.

### 18.4 Reproducibility status

Four levels of reproducibility are distinguished. Each claim is limited to what was actually observed.

| Level | Claim | Status |
|---|---|---|
| Sampled provenance verification | Cached Sentinel-1 rasters equal the remote source for the recorded item IDs | **Verified in sampled windows**: 27 of 27 windows identical, 0 NoData-mask mismatches. Run in the original working copy on 28 December 2026 and again in the fresh-clone working copy on 29 December 2026 (`provenance_verification.csv`). This samples three 512 × 512 windows per raster, not every pixel |
| Cached-data reproducibility | Notebooks 01–05 regenerate all maps and statistics from the cached inputs; the flood map re-derives exactly from the cached dB rasters | **Demonstrated**: 28 December 2026 in the original working copy (0 differing flood-map pixels), and 29 December 2026 in the fresh-clone working copy |
| Pipeline execution in a fresh clone | `python scripts/run_all.py` completes in a newly cloned working copy | **Completed on 29 December 2026** in a fresh clone of the repository, on the author's machine. It fetched or reused the Sentinel-1 and ancillary inputs, verified provenance (27 of 27 windows identical), executed the five notebooks, passed 57 tests, and generated the workflow diagram and the PDF. Limits of this evidence: (i) some inputs were already in that clone's cache, retrieved by two earlier interrupted invocations, so not every input was downloaded during the completing run; (ii) it used the author's existing Python installation, not a newly created environment; (iii) it was the same machine as development. In that copy, the five Sentinel-1 VV inputs (pre, post, recession, 23 June and dry-season median) were pixel-identical to the original working copy, and the exposure results were unchanged. The only difference was the total OSM road-network length (17,048.6 km on 29 December against 17,047.3 km on 28 December), because OSM is edited continuously; the road length within the mapped water did not change (4.81 km) |
| Full clean-room reproduction | One uninterrupted run from an empty cache, in a new environment, on a different machine | **Not demonstrated** |
| Future re-download | Re-downloading gives identical inputs | Depends on the data providers. OSM and the building footprints change over time, and the Planetary Computer items and RTC processing version must remain available unchanged |

### 18.5 Outputs

* **Surface-water change:** `data/processed/flood_extent_20260630.tif` (GeoTIFF, uint8) and `.gpkg` (polygons, EPSG:4326).
* **Additional layers:**
  * VV ∧ VH extent;
  * detection frequency (0–20);
  * persistence on 12 July;
  * attribution classes;
  * alternative-baseline maps.
* **Statistics:** all tables are in `outputs/statistics/` as CSV/JSON, including `exposure_sensitivity.csv`, `sentinel1_provenance.csv` and `provenance_verification.csv`.
* **Maps:** in `outputs/maps/` as PNG at 300 dpi and PDF.

### 18.6 Statement on use of data and claims

All quantitative statements in this report come from the outputs listed above; no figures were estimated outside the workflow. The exposure figures are spatial overlaps, not confirmed impacts. Press reports are cited for event documentation only. Contains modified Copernicus Sentinel data (2025–2026), processed to RTC γ⁰ by Microsoft Planetary Computer. This work has not been peer-reviewed or independently scientifically validated.
