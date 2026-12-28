# Methodology

This document specifies the workflow in enough detail for independent reproduction. Data provenance, the execution record and the reproducibility status are in [`data_provenance.md`](data_provenance.md). Every parameter lives in [`src/config.py`](../src/config.py). Every step is executed in the notebooks in `notebooks/`, which are generated from `notebooks/src/*.py` by `scripts/build_notebooks.py`.

## 1. Workflow overview

```mermaid
flowchart TD
    A[Archive screening<br/>STAC search of all S1 IW scenes over Lagos<br/>for 3 documented flood events] --> B{Event selection<br/>image on documented flood day,<br/>same-track pre-image}
    B -->|28 Jun - 1 Jul 2026| C[Planetary Computer sentinel-1-rtc<br/>provider RTC gamma0 from GRD, read remotely<br/>S1D pre 18 Jun / post 30 Jun / 12 Jul, orbit 95]
    C --> D[Grid alignment 10 m UTM 31N<br/>validity mask]
    D --> E[Lee 5x5 speckle filter<br/>linear domain, ENL 4.4]
    E --> F[gamma0 dB]
    F --> G[Split-based Otsu thresholds<br/>per image and polarisation]
    G --> H[Change detection<br/>water post AND not water pre AND dVV < -3 dB]
    I[JRC GSW occurrence<br/>ESA WorldCover 2021] --> J[Reference-water mask]
    K[Copernicus DEM GLO-30] --> L[Slope, Horn 1981]
    J --> M[Masking + MMU 8 px]
    L --> M
    H --> M
    M --> N[Flood extent raster + polygons]
    N --> O[Sensitivity analysis<br/>20 threshold configs + one-at-a-time]
    N --> P[Temporal consistency<br/>12 Jul recession; VV vs VH]
    N --> Q[Exposure = spatial overlap<br/>WorldPop 2025, MS buildings, OSM roads<br/>+ positional and definitional ranges]
    N --> R[Terrain analysis<br/>elevation, slope, distance to water]
    G --> S[Water-classifier test<br/>vs JRC reference samples]
    N --> T[Plausibility vs press-reported locations]
```

## 2. Event and image selection

1. Three documented events were screened: 15–16 July 2021, early August 2025 and 28 June – 1 July 2026. Documentation comes from the national meteorological agency (NiMet) statements reported in the press, and from contemporaneous news reports.
2. For each event, all Sentinel-1 IW scenes intersecting Lagos within about ±4 weeks were retrieved from the STAC catalogue. For each of the first three acquisitions from two days before the documented main flood day onwards, we recorded how many days after the flood day the image was taken, and whether a pre-event acquisition existed on the same relative orbit (`outputs/statistics/event_screening.csv`). The press gives the *day* of the worst flooding, not the hour of the peak, so no "lag from peak" is computed.
3. Selection criteria, in order:
   1. a post-event image on, or as close as possible to, the documented main flood day, because urban pluvial floods recede within hours to days;
   2. an identical-geometry pre-event image (same relative orbit; preferably the same satellite);
   3. independent documentary evidence.

   The June 2026 event is the only one with an image on the documented flood day (30 June, 06:29 WAT). The others were first imaged three days after their flood day. Whether rain was falling at the 06:29 overpass is inferred from press reports, not measured.
4. Pair: Sentinel-1D, relative orbit 95, 18 June → 30 June 2026 (12-day repeat, same sensor, so there is no inter-unit calibration offset). The 12 July image (same sensor and track) is used for recession analysis. The 23 June Sentinel-1A image and a dry-season median (eight Sentinel-1A scenes, December 2025 – February 2026) serve as alternative baselines.

## 3. Input data and preprocessing

**Input.** Microsoft Planetary Computer STAC collection `sentinel-1-rtc`: Sentinel-1 RTC γ⁰ (linear power), which the data provider derived from Copernicus Sentinel-1 IW GRD scenes. The COGs were read remotely with `odc-stac` (anonymous, signed URLs) and cached as GeoTIFFs. No original GRD product was downloaded or processed in this project, and Google Earth Engine was not used. Item IDs, platform, time and orbit for each image are listed in [`data_provenance.md`](data_provenance.md#3-sentinel-1-provenance-table).

**Resolution.** Pixel spacing is 10 m. The native radar resolution of IW GRD-HD is about 20 m (range) × 22 m (azimuth), so adjacent pixels are correlated and features narrower than about 20 m are not resolved.

The `sentinel-1-rtc` product has already undergone the following steps by its producer:
- border- and thermal-noise removal;
- radiometric calibration;
- radiometric terrain flattening to γ⁰ (Small, 2011) using GLO-30;
- orthorectification to 10 m UTM.

**These steps were not repeated.** This study added:

| Step | Detail |
|---|---|
| Grid | Fixed 18,507 × 3,699 grid, 10 m, EPSG:32631, upper-left (466,490 m, 740,850 m), snapped to the product's pixel lattice. All remote assets are offset by whole pixels, so nearest-neighbour loading copies values without resampling (verified, `provenance_verification.csv`) |
| Validity / NoData | Remote NoData −32768 and γ⁰ ≤ 0 → NaN in float32 rasters; derived uint8 rasters use 255 outside the domain; analysis domain = Lagos State ∩ valid pre ∩ valid post |
| Speckle | Lee (1980) filter, 5 × 5, multiplicative model, `W = clip(1 − Cu²/Ci², 0, 1)`, `Cu² = 1/ENL`, ENL = 4.4 (product metadata), applied to linear power in 512-row overlapping strips |
| dB | `σ_dB = 10·log10(γ⁰)` after filtering (filtering in dB would bias the mean) |
| Change | `ΔVV = VV_post,dB − VV_pre,dB` (the log-ratio of linear powers) |

## 4. Water classification: split-based Otsu

Otsu's (1979) method maximises the between-class variance of a two-class split. It is unreliable when one class (water) is a small fraction of the histogram. Following the split-based logic of Martinis et al. (2009) and Chini et al. (2017):

1. Tile the image into 256 × 256-pixel (2.56 km) tiles; keep tiles that are ≥ 90 % valid.
2. In each tile compute the Otsu threshold *t* and Ashman's D: `D = √2 |μ₁ − μ₂| / √(σ₁² + σ₂²)`. Keep tiles with D ≥ 2 and a water fraction between 10 % and 90 % (Ashman et al., 1994).
3. Pool the pixels of the 200 most bimodal tiles and apply Otsu once more over the range [−35, 5] dB with 256 bins.

The procedure is applied independently to each image and polarisation, using only pixels inside the analysis domain.

## 5. Flood (new inundation) rule

```
flood = (VV_post < T_post) ∧ (VV_pre ≥ T_pre) ∧ (ΔVV < −3 dB)
        ∧ ¬reference_water ∧ (slope ≤ 5°) ∧ (connected patch ≥ 8 px, 8-connectivity)
reference_water = (JRC GSW v1.3 occurrence ≥ 80 %) ∨ (WorldCover 2021 = 80)
```

Justification of the fixed parameters:

* **−3 dB change**: a halving of backscattered power. It is well above the speckle-filtered noise of a single 5 × 5-filtered pixel and above the background wetting shift observed between the dates (median +0.27 dB, inter-quartile range −0.85 to +1.47 dB). It is varied from −2 to −5 dB in the sensitivity analysis.
* **slope ≤ 5°**: ponding on steeper slopes is implausible, and radar shadow in steep terrain mimics water. Lagos is very flat, so this mask has little effect (tested at 2°, 10° and with no mask).
* **8-pixel minimum mapping unit (800 m²)**: removes residual speckle clusters while retaining street-block-scale water. Tested at 1, 25 and 100 pixels.
* **Reference water**: see §6.

## 6. Iteration log: reference-water mask

*Iteration 1* excluded only JRC occurrence ≥ 80 %. A diagnostic of its output (`outputs/statistics/iteration1_diagnosis_jrc_only_mask.csv`) showed that the largest share of "new water" lay on lagoon surfaces mapped as water by WorldCover. These pixels had a median pre-event VV of about −9 dB, far too bright for calm water. That signature is consistent with wind roughening or floating vegetation such as water hyacinth. They darkened on 30 June and were mostly still dark on 12 July. They record a change in the *state* of an existing water body, not new inundation. *Iteration 2* (final) adds WorldCover class 80 to the mask. The decision relied only on the physical signature: no flood reference data exist, and none were used. Iteration 1 is retained as a sensitivity case.

## 7. Attribution of mapped inundation

Each mapped pixel is attributed by:
* **historical water frequency**: JRC GSW v1.3 occurrence = 0 (land never observed as water 1984–2020) versus > 0 (seasonal/intermittent water area);
* **persistence**: still classified as water on 12 July (using that image's own Otsu threshold) versus drained.

Transient inundation of never-water land is the strongest evidence of event-related flooding. Persistent inundation of seasonal-water areas is more consistent with rainy-season wetland and floodplain filling, to which the event may have contributed.

## 8. Area computation

Areas are computed on the 10 m UTM grid and corrected per pixel by the inverse areal scale factor of UTM, obtained from `pyproj` (`Proj.get_factors`). This makes them equivalent to equal-area square kilometres. The correction across Lagos is < 0.1 %. Vector areas and lengths are computed in a Lambert Azimuthal Equal-Area projection centred on Lagos (`+proj=laea +lat_0=6.5 +lon_0=3.5`).

## 9. Exposure

* **Population**: the flood mask is aggregated to the WorldPop grid as an inundated fraction *f* (average resampling of the boolean mask). Three estimators bracket the result:
  * central: Σ pop·f;
  * upper: Σ pop over cells with f > 0;
  * conservative: Σ pop over cells with f ≥ 0.5.

  Only cells ≥ 50 % inside the analysis domain are counted.
* **Buildings**: a footprint is *intersecting* if it intersects any flood polygon, and *centroid-in-flood* if its centroid pixel is flooded. Both counts are reported as a share of footprints whose centroid lies in the analysis domain.
* **Roads**: OSM centrelines are clipped to the flood polygons and their length is measured in LAEA, aggregated by road class.
* **Geometry repair**: raster polygonisation creates self-touching rings (381 of 1,770 polygons). Polygons are repaired with `make_valid`, which did not change any count.
* **Exposure means spatial overlap** with water mapped at one instant. It is not a confirmed impact.
* **Assumptions behind the population figures**:
  * WorldPop is a model (random-forest dasymetric disaggregation of projected census totals);
  * the central estimator assumes people are spread uniformly within each about 92 m cell;
  * residence is not daytime location.

  The three estimators bracket only the aggregation assumption, not the model error.
* **Sensitivity of exposure** (`exposure_sensitivity.csv`):
  * *positional*: polygons buffered by +10 m and +20 m, and shifted by 20 m in eight directions;
  * *definitional*: exposure recomputed for the stable core (≥ 15/20 configurations), the VV ∧ VH layer, and the 23 June and dry-season baseline maps.

## 10. Terrain analysis

Slope uses Horn's (1981) operator on GLO-30, bilinearly resampled to 10 m. Distance to reference water is a Euclidean distance transform. Inundated and non-inundated *analysed land* are compared with descriptive statistics, binned inundation fractions and the probability of superiority A = P(X_flood < X_dry), estimated from 200,000-pixel random samples. p-values are deliberately not reported, because with millions of spatially autocorrelated pixels they carry no information.

## 11. Sensitivity analysis

* **Threshold grid**: offsets of −1 to +1 dB on both Otsu thresholds × change thresholds of −2 to −5 dB (20 configurations); per-pixel detection frequency is stored.
* **One-at-a-time**:
  * minimum patch size (1, 25, 100 px);
  * slope mask (2°, 10°, none);
  * reference-water definition;
  * single common threshold;
  * no speckle filter;
  * pre-event baseline (23 June 2026 Sentinel-1A; dry-season median).
* **Agreement metrics.** Spatial agreement with the primary map P is reported for each alternative A as:
  * the Jaccard index |A ∩ P| / |A ∪ P|;
  * the share of A in P;
  * the share of P in A.

## 12. Validation design

* **Water classifier**: tested against JRC reference water (occurrence ≥ 90 %) and stable land (occurrence = 0 and not WorldCover water/wetland/mangrove). Both classes are eroded by 3 pixels. Samples are drawn on a 500 m lattice, up to 2,500 per class (seed 42). Thresholds are unsupervised, so there is no leakage.
* **Flood map**: no independent contemporaneous reference exists (all optical scenes cloud-covered, no Copernicus EMS activation). No flood accuracy metrics are reported. The map is assessed through sensitivity analysis, temporal and polarimetric consistency, and a plausibility check against press-reported neighbourhoods.
* **Built-up diagnostic**: ΔVV of built-up pixels within 1 km of reported locations is compared with built-up pixels elsewhere. This records what the radar saw; it cannot tell apart the possible reasons for non-detection.
* **Software tests**: `tests/test_core.py` (24 tests) checks the numerical functions on synthetic arrays; `tests/test_retrieval.py` (31 tests) checks retries, downloads and failure handling with simulated faults. These are software tests, not validation of the flood map.

## References

See [`research_report.md`](research_report.md#17-references).
