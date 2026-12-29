# Limitations

This project is a **retrospective, single-event Earth Observation study of detected surface-water change**. It is not an operational flood-warning or flood-risk system, and it does not model flood probability or future hazard.

## 1. What a C-band SAR snapshot can and cannot see

| Situation | Sentinel-1 response | Consequence for this map |
|---|---|---|
| Open water on bare soil, grass, cropland, wetland | Specular reflection → strong decrease in backscatter | **Detected** (the method is designed for this) |
| Flood water in narrow streets between buildings | Mixed pixel; wall–water double bounce can *increase* backscatter; layover and shadow from buildings (literature) | **Likely missed.** Almost no new water was mapped near the press-reported urban locations. This is an observation; SAR physics is one plausible explanation alongside timing, roughened water and absence of water at the overpass time |
| Flooded vegetation (mangrove, tall grass, forest) | Trunk–water double bounce → increase | Missed by a darkening-based rule |
| Wind-roughened or rain-hit flood water | Bragg/rain scattering → water appears bright | Missed. Rain at the 06:29 WAT overpass is likely from press reports of > 12 h of rain, but it is inferred, not measured |
| Smooth dry surfaces (tarmac, sand, runways), radar shadow | Dark in all images | Mostly removed by change detection; residual false positives where surfaces changed (e.g. construction) |
| Water present before the event | Dark in both images | Not counted as new (correct), but floods that began in the preceding two weeks are also excluded |

## 2. Temporal sampling

* There is a single post-event acquisition at 05:29 UTC (06:29 WAT) on 30 June 2026, the documented main flood day. The hour of the flood peak is unknown. The rain is reported to have continued until about 14:00 WAT, so the map shows the state at the overpass, not the maximum or duration.
* The pre-event image (18 June) falls in the rainy season. Lagos authorities reported flash floods during the preceding two weeks, so the baseline may already contain some water.
* **Baseline sensitivity is the largest uncertainty in location.** The 23 June Sentinel-1A baseline gives a similar total but low spatial agreement with the 18 June map (Jaccard 0.21). The dry-season median more than doubles the area.
* The 12 July image shows persistence, but it cannot separate event water from seasonal rise in wetlands and lagoon margins.

## 3. Validation

* **No independent, contemporaneous flood reference exists.** All Sentinel-2 and Landsat scenes around 30 June are cloud-covered over Lagos, and no Copernicus EMS activation was found. **No flood-map accuracy metrics are reported.**
* The accuracy figures that *are* reported (against JRC GSW) test the separation of stable water from stable land. They do not test flood detection.
* The press-report plausibility check is qualitative. Reports name neighbourhoods, not mapped extents, and are biased towards roads and central districts.
* The 57 unit tests are **software tests on synthetic arrays and simulated failures**. They show the code behaves as specified; they are not scientific validation of the flood map.

## 4. Ancillary data

* **Copernicus DEM** is a surface model. In built-up areas it reflects building heights, its vertical error is metre-scale, and Lagos's relief is small. The terrain results are therefore descriptive associations only.
* **JRC GSW v1.3** ends in 2020 and **WorldCover** represents 2021. Land reclamation and shoreline change since then (e.g. along the Lekki coast and lagoon margins) are not reflected in the reference-water mask.
* **WorldPop 2025** is a modelled population surface, not a census. The assumption that people are distributed uniformly within a 100 m cell, together with the lack of a recent Nigerian census, makes local exposure estimates highly uncertain. Exposure is reported as a range.
* **Microsoft building footprints** are incomplete in dense informal settlements and newly built areas, and their source imagery dates vary.
* **OpenStreetMap roads** are centrelines without width, and completeness varies.

## 5. Spatial coverage and scale

* Sentinel-1 relative orbit 95 does not cover about 75 % of Badagry LGA. Western Lagos is therefore only partially analysed.
* The pixel spacing is 10 m but the native radar resolution is about 20 × 22 m. With an 800 m² minimum mapping unit, small ponds, gutters and narrow streets are not mapped.
* LGA statistics depend on the GRID3 boundaries distributed through geoBoundaries. The state polygon includes lagoon surfaces.

## 6. Interpretation boundaries

* "Exposed" means spatial overlap with mapped water at one moment. It does not mean affected, displaced, damaged or impassable, and no impact was confirmed.
* Building and road counts change by a factor of 2–3 when the mapped edges move by 10–20 m (`exposure_sensitivity.csv`). Population figures depend on the aggregation rule (190–10,555) and on a model.
* The analysis shows *where open water appeared*. It does not show *why*: drainage, land cover, tides and lagoon levels were not modelled.
* Results apply to this event and this sensor geometry; they should not be generalised to Lagos flood risk.

## 7. Data provenance and reproducibility

* The Sentinel-1 data are the provider's RTC γ⁰ product (Microsoft Planetary Computer `sentinel-1-rtc`, derived from GRD), accessed remotely. The project did not process original GRD data, so errors in the provider's processing would carry through.
* Cached rasters were verified against the remote source in sampled windows only.
* Notebooks 01–05 have been re-executed from the cached data. `scripts/run_all.py` completed in a fresh clone on the author's machine on 29 December 2026, but with some inputs already cached and the existing Python installation. A full clean-room reproduction (empty cache, new environment, different machine) has **not** been demonstrated. See [`data_provenance.md`](data_provenance.md#8-reproducibility-status).
* Google Earth Engine was not used; `gee/flood_mapping_gee.py` was never executed.
