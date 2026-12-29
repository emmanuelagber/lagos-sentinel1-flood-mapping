# Technical interview preparation sheet

*A study aid for explaining and defending the Lagos Sentinel-1 surface-water change-detection project. All numbers refer to the outputs in `outputs/statistics/` (v1.2.0).*

---

## 1. The 60-second pitch

> I studied the June 2026 Lagos flood with Sentinel-1 radar. I screened three documented flood events against the Sentinel-1 archive. Only one had an image on the documented main flood day, at 06:29 local time, with an identical-geometry image 12 days earlier. I used the radiometrically terrain-corrected product that Microsoft Planetary Computer derives from GRD, read remotely through STAC. My Python pipeline applies speckle filtering, split-based Otsu thresholding, change detection, and masks for permanent water, slope and minimum patch size. It detected about 6 km² of new open surface water, mainly in wetland and peri-urban parts of Epe and Ibeju-Lekki.
>
> That water overlapped about a hundred building footprints and about 5 km of road, but those counts change two- to threefold if the edges move by one or two pixels. The modelled population overlap ranges from 190 to 10,555 depending on the estimator. No independent reference existed, so I didn't report flood accuracy. Instead I ran sensitivity and consistency analyses. They show the baseline image matters most: another baseline gives a similar area in different places. Almost no water was detected near the reported street flooding in the city centre. That is consistent with known limits of C-band SAR in dense cities, but timing and rain-roughened water could also explain it, and I can't separate those.

## 2. Key numbers to remember

| Item | Value |
|---|---|
| Data source | Microsoft Planetary Computer `sentinel-1-rtc`: provider RTC γ⁰ from GRD, read remotely (no GRD downloaded; GEE never run) |
| Post-event image | Sentinel-1D, 30 Jun 2026 05:29 UTC (06:29 WAT), desc. relative orbit 95, documented flood day; peak hour unknown |
| Pre-event image | Sentinel-1D, 18 Jun 2026 (same orbit, 12-day repeat) |
| Analysis domain | 3,432.9 km² = 91.2 % of Lagos State (Badagry 25 % covered); 10 m spacing, ~20 × 22 m native resolution |
| Thresholds (VV) | pre −12.27 dB, post −12.11 dB |
| Mapped new water | 6.12 km², 1,770 patches |
| Threshold sensitivity | 3.22–9.57 km² (20 configs); stable core 3.72 km² |
| Top LGAs | Epe 3.06, Ibeju-Lekki 1.87, Ikorodu 0.56 km² |
| Built-up share of inundation | 1.4 % |
| Modelled population overlap (areal-weighted / bracket) | 1,139 / 190–10,555 |
| Buildings intersecting | 109 of 1,069,497; 92–165 under 20 m shifts; 204 / 370 with +10 / +20 m buffer |
| Roads | 4.81 km of 17,047 km; 2.3–5.4 km under 20 m shifts; 10.9 / 16.7 km with buffers |
| Baseline sensitivity | 23 June: 5.7 km², Jaccard 0.21; dry season: 14.2 km², Jaccard 0.10 |
| Still water on 12 July | 64.5 % |
| VV–VH Jaccard | 0.29 (40 % of VV map confirmed by VH) |
| Classifier F1 vs JRC | 0.979 pre VV, 0.938 post VV |

## 3. Algorithms: what, why and how

### 3.1 SAR backscatter and γ⁰
* **What:** the radar measures the energy scattered back to the sensor. γ⁰ is backscatter normalised by the illuminated area projected perpendicular to the look direction, with terrain flattening (Small, 2011).
* **Why water is dark:** calm water acts as a mirror (specular reflection) and sends energy away from the sensor. Rough land scatters diffusely.
* **Why VV is primary:** for calm water, VV has higher water–land contrast than VH. VH has lower overall signal and is closer to the noise floor. I used VH as an independent check.

### 3.2 Speckle and the Lee filter
* Speckle is multiplicative coherent interference. Intensity follows a gamma distribution with variance governed by the equivalent number of looks (ENL).
* The Lee (1980) filter estimates each pixel as local mean + W·(pixel − local mean), with W = 1 − C_u²/C_i². C_u is the speckle coefficient of variation (1/√ENL) and C_i is the local coefficient of variation. In homogeneous areas C_i ≈ C_u, so W → 0 (smooth). At edges C_i ≫ C_u, so W → 1 (preserve).
* **Why linear domain:** speckle is multiplicative in linear power. Averaging dB values gives a biased (geometric) mean.
* **Why 5 × 5:** a balance between noise reduction and preserving small water bodies at 10 m spacing (native resolution is about 20 × 22 m, so a 5 × 5 window spans roughly 2–2.5 resolution cells). Removing the filter increased the mapped area by 19 %.

### 3.3 Otsu and split-based Otsu
* **Otsu (1979)** chooses the threshold that maximises between-class variance of a histogram, which is equivalent to minimising within-class variance.
* **Problem:** when water is a small fraction of a scene, the histogram is not bimodal and Otsu fails.
* **Split-based approach** (Martinis et al., 2009; Chini et al., 2017): tile the image, keep tiles whose histograms are clearly bimodal, then compute Otsu on the pooled pixels of those tiles. Bimodality is measured by Ashman's D, D = √2·|μ₁ − μ₂|/√(σ₁² + σ₂²), with D > 2 indicating clean separation.

### 3.4 Change detection rule
`water(post) ∧ ¬water(pre) ∧ ΔVV < −3 dB ∧ ¬reference water ∧ slope ≤ 5° ∧ patch ≥ 8 px`
* The **water(pre)** test removes surfaces that are always dark: roads, runways, sand, radar shadow, existing water.
* **ΔVV < −3 dB** requires a real drop in backscatter (halving of power). This guards against pixels that sit just below the threshold on both dates.
* The **reference-water mask** stops changes in the state of existing water bodies from being counted as floods.
* **Slope** removes shadow and implausible ponding.
* The **MMU** removes speckle clusters.

### 3.5 Area in equal-area terms
* UTM is conformal, not equal-area. I multiplied each pixel's area by its inverse areal scale factor from pyproj (< 0.1 % correction in Lagos). Vector lengths and areas were computed in a Lambert Azimuthal Equal-Area projection.
* Why mention a 0.1 % correction? Because the brief required equal-area areas, and it shows I know *why* UTM areas are approximately right here, and where they would not be (far from the central meridian).

### 3.6 Exposure estimators
* **Areal weighting:** population × inundated fraction of the cell. This assumes people are evenly distributed within a 92 m cell. That is unrealistic, because people live in buildings and the water is mostly beside them.
* **Any-overlap:** upper bound; any cell touched counts fully.
* **Majority:** conservative; only cells ≥ 50 % inundated count.
* Reporting all three shows how much the answer depends on the aggregation rule: almost two orders of magnitude here. None captures the error of the WorldPop model itself; Nigeria's last census was in 2006.
* **Buildings and roads:** counts change two- to threefold with 10–20 m edge changes, so they are orders of magnitude, not counts.

### 3.7 Terrain statistics
* **Probability of superiority:** A = P(X_flood < X_dry). It is the Mann–Whitney U statistic divided by n₁n₂. 0.5 means no difference; 1.0 means complete separation.
* **Why no p-values:** with 27 million spatially autocorrelated pixels, every difference is "significant". Effect size is what matters.

## 4. Key decisions and how to defend them

| Decision | Justification | Alternative considered |
|---|---|---|
| June 2026 event, not the better-known July 2021 event | Only event with an image on the documented main flood day (the others: 3 days later). Urban pluvial floods recede within hours to days | July 2021: well documented but first imaged 3 days after the flood day |
| Planetary Computer RTC instead of processing GRD myself or using Google Earth Engine | No GEE credentials. RTC is terrain-flattened γ⁰, which suits radiometric comparison. Anonymous STAC access needs no account. The trade-off: I rely on the provider's processing | GEE script written but never executed |
| Same-sensor (S1D–S1D) pair | Identical geometry and calibration. Removes an inter-unit offset | S1A 23 June tested: similar area, Jaccard 0.21 |
| Adding WorldCover water to the mask (iteration 2) | Iteration 1 had 43 % of "flood" on lagoon surfaces, with bright pre-event VV (−9.4 dB) and 84 % still dark 12 days later: state changes of water bodies, not floods | Kept as sensitivity case (10.9 km²) |
| No ML classifier | No training or reference data; thresholding is physically interpretable and transferable; ML would add opacity without a way to validate it | Random forest or U-Net would need labelled flood data |
| No flood accuracy metrics | No independent contemporaneous reference: optical imagery all cloudy, no CEMS activation. Fabricating a reference would be circular | Sensitivity + consistency + plausibility instead |

## 5. Likely questions and model answers

**Q: Why did your map miss the flooding everyone reported?**
I record it as an observation: almost no detections near the 23 press-reported locations. Built-up land near those places shows the same backscatter change as built-up land elsewhere. The most likely explanation comes from the literature:
* streets are narrower than the radar's roughly 20 m resolution and are flanked by walls;
* water at the foot of a wall can strengthen the double-bounce return, so flooded streets get *brighter*, not darker;
* layover and shadow contaminate the signal.

But I can't exclude other explanations:
* the image is from 06:29, and street water may not yet have built up, or may have drained, at some places;
* the press suggests it was raining, which roughens water, but I have no hourly rainfall record;
* some reported places may not have been flooded at that moment.

Coherence-based methods (Chini et al., 2019) and ground reference data would be needed to tell these apart.

**Q: How do you know the 6.1 km² is not just noise?**
I don't know it is all real; I can show it is not random speckle:
* It survives a 5 × 5 filter, a −3 dB change requirement and an 8-pixel MMU.
* 3.7 km² appears in at least 15 of 20 threshold configurations.
* It clusters on low (median 0.5 m), flat land near water.
* 40 % is also detected in VH.
* 64.5 % persists to 12 July.

It is not, however, free of commission. I identified probable look-alikes at a tank farm, on beaches and at lagoon-margin enclosures.

**Q: What is the biggest source of uncertainty?**
The baseline image.
* **Dry-season baseline.** It more than doubles the area (14.2 km²), because it captures all seasonal wetting since February.
* **23 June baseline.** It gives a similar total (5.7 km²), but the Jaccard index with the primary map is only 0.21, so the two agree poorly on *where* the water is. Possible reasons: the landscape was already wet and changing in the fortnight before the event; Sentinel-1A and -1D differ slightly; many detections sit close to the thresholds.

The *magnitude* is more robust than the *location* of individual patches. For exposure, edge position matters just as much: a 10 m buffer nearly doubles the building count.

**Q: Why is there less open water on 30 June than on 18 June overall (692 vs 724 km²)?**
Wind and rain roughened the lagoons during the storm, raising backscatter, so some permanent water was classified as land. This shows in the post-event classifier recall: 0.889, against 0.968 before the event.

**Q: Isn't your elevation result circular?**
Partly. Water near lagoons is easier to detect, and the DEM sets water and shorelines to about 0 m. That's why I report it as a descriptive association, not a susceptibility coefficient.

**Q: What would you do with more time or resources?**
1. Coherence change from SLC data for urban areas.
2. A multi-temporal statistical baseline instead of a single pre-image.
3. Crowdsourced or drone reference data for genuine validation.
4. A multi-event inventory since 2015.
5. Comparison with a drainage or hydrodynamic model.

**Q: Where exactly did your satellite data come from?**
From Microsoft Planetary Computer's `sentinel-1-rtc` collection. That is Sentinel-1 GRD which the provider has already calibrated, noise-corrected, terrain-flattened and orthorectified to γ⁰.
* **Access.** I read the cloud-optimised GeoTIFFs remotely through the STAC API and cached them on my grid. I did not download or process the original GRD files, and I did not use Google Earth Engine.
* **Records.** Every cached file carries its STAC item ID.
* **Check.** I re-read windows of the remote data and compared them pixel by pixel with my cached files: all identical.
* **What that does not prove.** It doesn't verify the provider's own RTC processing against ESA's GRD.

**Q: How reproducible is it?**
* **What is in place:**
  * all parameters live in one config file;
  * data are read by scripts from public catalogues, with item IDs recorded;
  * notebooks are generated from plain-Python sources and executed headlessly, and I re-ran all five after the corrections;
  * the flood map re-derives bit-for-bit from the cached rasters;
  * dependencies are pinned and the random seed is fixed.
* **Fresh clone:** `run_all.py` completed in a fresh clone on my own machine (29 Dec 2026). The first two attempts failed on flaky downloads, which is why the retrieval code now retries and resumes. Some inputs were already cached by those attempts, so I describe it as a fresh-clone run with partial cache, not a clean-room reproduction.
* **What I have not done yet:** a run from an empty cache, in a new environment, on a different machine.

**Q: What do your 57 tests show?**
They are software unit tests on small synthetic arrays. They check that dB conversion, the Lee filter, Otsu, the change rule, area correction, exposure estimators and polygonisation behave as specified. They are not validation of the flood map and contain no Lagos data.

**Q: Why should we trust a project that hasn't been peer-reviewed?**
Everything is open: data sources, provenance record, code, parameters, intermediate statistics and an iteration log. The log includes a mistake I found and corrected, and the corrections made after an independent audit: a timing claim based on an assumed peak hour, a dataset version error, and a mislabelled overlap metric. I report what I could not validate rather than hiding it.

## 6. Assumptions (be ready to state them)

1. A backscatter decrease of more than 3 dB to below the water threshold, on land not previously water, indicates new open surface water.
2. The 18 June image represents pre-event conditions. This is uncertain: flash floods were reported in the preceding two weeks.
3. JRC GSW v1.3 (to 2020) and WorldCover 2021 adequately represent permanent water in 2026.
4. Within a WorldPop cell, population is uniformly distributed (areal-weighting estimator), and the WorldPop model is a reasonable estimate of where people live.
5. Building footprints and OSM roads are complete enough for relative comparison. They are known to under-represent informal areas.
6. The provider's RTC processing is correct (not independently checked).
7. Rain at the overpass is inferred from press reports, not measured.

## 7. Limitations (concise list)

* Urban, under-vegetation and wind- or rain-roughened flooding are likely omitted (urban non-detection is an observation; its cause is not proven).
* Look-alike commission (tank farms, beaches, aquaculture or vegetation rings).
* A single snapshot: no maximum extent or duration; peak hour unknown.
* Baseline choice changes where water is mapped; exposure counts change two- to threefold with 10–20 m edge shifts.
* About 9 % of the State, mostly Badagry, is not covered.
* No independent flood reference, so no accuracy metrics.
* The DEM is a surface model.
* WorldPop is modelled; building footprints and OSM are incomplete.
* A single-event, retrospective study: not a risk model or a warning system.

## 8. Glossary

| Term | Meaning |
|---|---|
| GRD | Ground Range Detected: multi-looked, detected SAR product projected to ground range (the provider's input; not downloaded in this project) |
| RTC | Radiometric Terrain Correction: normalises backscatter for terrain-induced area variations (γ⁰) |
| IW | Interferometric Wide swath mode: Sentinel-1's main land mode, 250 km swath |
| VV / VH | Transmit vertical, receive vertical / horizontal polarisation |
| ENL | Equivalent Number of Looks: speckle level (higher = less speckle) |
| Double bounce | Two-reflection path (ground → wall → sensor) that gives very bright returns |
| Layover / shadow | Geometric distortions from tall objects or steep slopes |
| MMU | Minimum mapping unit |
| LAEA | Lambert Azimuthal Equal-Area projection |
| CEMS | Copernicus Emergency Management Service |
| STAC | SpatioTemporal Asset Catalog: the API used to search and read the imagery |
| Jaccard index | Intersection over union of two maps; 1 = identical, 0 = no overlap |
| Probability of superiority | P(random flooded pixel < random dry pixel), an effect size |
