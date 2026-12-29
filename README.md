# Sentinel-1 SAR-Based Surface-Water Change Detection and Spatial Exposure Assessment During the June 2026 Lagos Flood Event

*An open Earth Observation workflow for detecting new open surface water, assessing spatial exposure and documenting uncertainty*

![Map 10](outputs/maps/map10_final_composite.png)

> **Scope.** This is a retrospective research study of one documented flood event. It maps new open surface water *detected* by Sentinel-1 at one instant, and the assets and modelled population that spatially overlapped it. It is **not** an operational flood-warning system, it does not model flood hazard, risk or probability, and overlap is not a confirmed impact. Independent project; not peer-reviewed.

📄 **Full report:** [`reports/final_report.pdf`](reports/final_report.pdf) · [`docs/research_report.md`](docs/research_report.md)
🔬 **Method:** [`docs/methodology.md`](docs/methodology.md) · **Data:** [`docs/data_sources.md`](docs/data_sources.md) · **Provenance:** [`docs/data_provenance.md`](docs/data_provenance.md) · **Limitations:** [`docs/limitations.md`](docs/limitations.md)

---

## 1. Overview

Torrential rain fell on Lagos State between 28 June and 1 July 2026. Press reports describe more than 12 hours of rain on 30 June that submerged roads and homes across the city. Sentinel-1D passed over Lagos at **05:29 UTC (06:29 WAT) on 30 June 2026**, the day reported as the worst day of flooding. The hour of the flood peak is not known. This repository uses that acquisition, together with a same-sensor, same-orbit image from 18 June, to:

1. detect new open surface water by SAR change detection;
2. quantify its extent in equal-area terms by LGA and by land cover;
3. assess the buildings, roads and modelled population that spatially overlapped it, with sensitivity ranges;
4. describe its terrain context;
5. characterise uncertainty transparently. No independent flood reference exists, so this is done through sensitivity analysis rather than invented accuracy figures.

## 2. Motivation

Lagos is a fast-growing coastal megacity built around lagoons, wetlands and reclaimed land. It floods almost every rainy season, yet events are documented mostly through news and social media, which name places but do not map extent. Cloud cover blinds optical satellites during tropical storms. Radar is the only free, systematic observation available during the event. This project asks what a rigorous, open SAR workflow can (and cannot) tell us about a real Lagos flood.

## 3. Study area

**Lagos State**, Nigeria: 3,762.6 km² including lagoons, 20 Local Government Areas, about 13 million people (WorldPop 2025, a modelled estimate). The analysis unit is the State (geoBoundaries ADM1, GRID3 2022). The *metropolitan area* is the built-up subset, represented by ESA WorldCover built-up land. The Sentinel-1 swath covers **91.2 %** of the State; about 75 % of Badagry LGA is outside it.

![Map 01](outputs/maps/map01_study_area.png)

## 4. Research questions

| | Question |
|---|---|
| RQ1 | Can Sentinel-1 SAR detect the inundation of a documented Lagos flood event, and how sensitive is the detected extent to processing choices? |
| RQ2 | How is the detected inundation distributed across LGAs and land-cover types? |
| RQ3 | Which settlements, roads, buildings and populations coincided with the detected inundation? |
| RQ4 | How does detected inundation relate to elevation, slope and proximity to permanent water? |
| RQ5 | What are the limitations of SAR-based flood mapping in a dense, coastal, tropical city? |

## 5. Data

| Data | Version | Use |
|---|---|---|
| Sentinel-1 RTC γ⁰, provider-processed from IW GRD (Microsoft Planetary Computer `sentinel-1-rtc`), **accessed remotely** | S1D 18 Jun / **30 Jun** / 12 Jul 2026; S1A 23 Jun 2026; S1A dry-season median (8 items) | Surface-water change detection |
| geoBoundaries Nigeria ADM1/ADM2 | GRID3 2022, CC BY 4.0 | Boundaries |
| Copernicus DEM GLO-30 | 2021 | Slope mask, terrain |
| JRC Global Surface Water | v1.3 (1984–2020) | Reference water |
| ESA WorldCover | 2021 v200 | Reference water, land cover |
| WorldPop Global2 constrained | R2025A, 2025 | Population exposure |
| Microsoft Global ML Building Footprints | Dec 2026 | Building exposure |
| OpenStreetMap | Dec 2026 | Road exposure |

The exact item identifiers, licences and access methods are in [`docs/data_sources.md`](docs/data_sources.md). **No imagery is stored in this repository**; the fetch scripts retrieve everything.

**Sentinel-1 provenance in brief** (full record: [`docs/data_provenance.md`](docs/data_provenance.md)):
* **Source.** The imagery is Microsoft Planetary Computer's RTC γ⁰ product. The provider derived it from Copernicus Sentinel-1 GRD scenes, carrying out calibration, noise removal, terrain flattening and orthorectification.
* **Access.** The COGs are read anonymously via STAC/odc-stac (only the Lagos window is read) and cached locally. Reads are retried with fresh signed URLs; the eight dry-season scenes are cached one by one and all eight are required (see *Robust retrieval* in §11). **No original GRD product was downloaded or processed** in this project.
* **Verification.** The cached rasters were compared with the remote source in sampled windows on 28 Dec 2026 (27 of 27 windows pixel-identical).
* **Google Earth Engine** was **not** used; the script in `gee/` is an optional alternative that was never executed.

## 6. Method

* **Event selection.** Three documented events (2021, 2025, 2026) were screened against the Sentinel-1 archive. Only the 2026 event had an acquisition on the documented main flood day (06:29 WAT, 30 June). The others were first imaged three days after their flood day.
* **Preprocessing.** The provider's RTC product is already calibrated, noise-corrected, terrain-flattened and orthorectified; those steps were not repeated. This study added: a common 10 m grid (EPSG:32631, aligned to the product lattice, no resampling; native radar resolution about 20 × 22 m), a validity mask, a Lee 5 × 5 speckle filter in linear power, conversion to dB, and a log-ratio change image.
* **Water thresholds.** Split-based Otsu per image and polarisation: 256-pixel tiles, Ashman's D ≥ 2, the 200 most bimodal tiles.
* **Change rule.** `water(post) ∧ ¬water(pre) ∧ ΔVV < −3 dB ∧ ¬reference water ∧ slope ≤ 5° ∧ patch ≥ 8 px (800 m²)`, where reference water = JRC GSW v1.3 occurrence ≥ 80 % ∨ WorldCover water. Including WorldCover water was a documented second iteration (see the methodology).
* **Areas.** Per-pixel UTM scale-factor correction, giving equal-area km². Vector measurements in LAEA.
* **Exposure (spatial overlap).** Population with three estimators (areal-weighted, majority, any-overlap); building footprints intersecting the mapped water; OSM road length within it. Positional (±20 m shifts, +10/+20 m buffers) and definitional (stable core, VV ∧ VH, alternative baselines) ranges are reported.
* **Terrain.** Descriptive comparison of elevation, slope and distance to water, with probability-of-superiority effect sizes (no p-values).
* **Uncertainty.** A 20-configuration threshold grid; one-at-a-time tests of every parameter and of the baseline image, with Jaccard agreement; VV/VH agreement; persistence on 12 July; a plausibility check against press-reported places; a built-up backscatter diagnostic.

## 7. Workflow

```mermaid
flowchart TD
    A[Archive screening<br/>3 documented events] --> B{Event selection<br/>image on flood day, same-track pre-image}
    B -->|June 2026| C[Planetary Computer sentinel-1-rtc<br/>provider RTC γ⁰ from GRD, read remotely<br/>S1D 18 Jun / 30 Jun / 12 Jul, orbit 95]
    C --> D[10 m grid, validity mask<br/>Lee 5×5, dB, ΔVV]
    D --> E[Split-based Otsu thresholds]
    E --> F[Change detection rule]
    G[JRC GSW + WorldCover] --> H[Reference-water mask] --> F
    I[Copernicus DEM] --> J[Slope] --> F
    F --> K[New open surface water 30 Jun 2026]
    K --> L[Sensitivity & consistency]
    K --> M[Exposure overlap + ranges:<br/>WorldPop, buildings, OSM roads]
    K --> N[Terrain analysis]
    K --> O[Validation design & plausibility]
    L & M & N & O --> P[Maps, statistics, report]
```

## 8. Key maps

| | |
|---|---|
| ![Map 05](outputs/maps/map05_flood_extent.png) Map 05: new open surface water | ![Map 04](outputs/maps/map04_change_vv.png) Map 04: VV change |
| ![Map 06](outputs/maps/map06_infrastructure_exposure.png) Map 06: buildings and roads (overlap) | ![Map 07](outputs/maps/map07_population_overlap.png) Map 07: modelled population (overlap) |
| ![Map 08](outputs/maps/map08_elevation.png) Map 08: elevation | ![Map 09](outputs/maps/map09_slope.png) Map 09: slope |
| ![Map 02](outputs/maps/map02_pre_event_vv.png) Map 02: pre-event VV | ![Map 03](outputs/maps/map03_post_event_vv.png) Map 03: post-event VV |

All maps are in [`outputs/maps/`](outputs/maps) as PNG (300 dpi) and PDF. Each has a title, legend, scale bar, north arrow, CRS and data credits.

## 9. Findings

These results come from the executed notebooks; the tables are in [`outputs/statistics/`](outputs/statistics).

* **Extent (RQ1).** **6.1 km²** of new open surface water in 1,770 patches, within the 3,433 km² analysed.
  * Across the 20-configuration threshold range: **3.2–9.6 km²**, with a stable core of **3.7 km²** detected in ≥ 15 of 20 configurations.
  * 64.5 % was still water on 12 July.
  * 3.0 km² lay on land never observed as water (JRC GSW v1.3, 1984–2020).
* **Baseline sensitivity.** The location of mapped water depends strongly on the pre-event image.
  * The 23 June Sentinel-1A baseline gives a similar total (5.7 km²) but low agreement with the 18 June map (Jaccard 0.21).
  * A dry-season baseline more than doubles the area (14.2 km², Jaccard 0.10).
* **Distribution (RQ2).**
  * By LGA: Epe 3.06 km² (50 %), Ibeju-Lekki 1.87 km² (31 %), Ikorodu 0.56 km² (9 %). The dense metropolitan core shows ≈ 0.
  * By land cover: herbaceous wetland 52 %, tree cover 16 %, mangrove 11 %, grassland 11 %, **built-up 1.4 %**.
* **Exposure (RQ3). Spatial overlaps, not confirmed impacts.**
  * **Modelled population:** **1,139** (areal-weighted; 190–10,555 depending on the aggregation rule; WorldPop is a model).
  * **Building footprints:** **109** of 1.07 million; 92–165 if the mapped edges shift by 20 m; 204 / 370 with a +10 / +20 m buffer.
  * **OSM roads:** **4.8 km** of a 17,047 km network; 2.3–5.4 km under 20 m shifts; 10.9 / 16.7 km with buffers. The road overlap is mostly in the Lekki–Ibeju-Lekki corridor (Eleko Beach Road 1.7 km, Lagos Coastal Highway 0.3 km).
* **Terrain (RQ4).** Compared with non-mapped land, mapped water had:
  * median elevation 0.5 m vs 8.3 m;
  * median slope 0.4° vs 2.0°;
  * median distance to permanent water 94 m vs 1,401 m.

  The probabilities of superiority were 0.84, 0.78 and 0.85. These are descriptive associations, not causes.
* **Urban observation (RQ5).** Almost no new open water was mapped near the 23 press-reported urban flood locations. Built-up land near those locations shows the same backscatter change as built-up land elsewhere. This is recorded as an observation.
  * **Candidate explanations:** known C-band SAR limits in dense built-up areas (layover, shadow, double bounce); the timing of the single 06:29 overpass; rain-roughened water; water too narrow for the about 20 m native resolution.
  * **What the data cannot settle:** which of these explanations applies.
* **Validation.** All optical imagery was cloud-covered and there was no Copernicus EMS activation, so **no flood-map accuracy metrics are reported**.
  * **Classifier test.** The water/land classifier agrees with JRC reference water at F1 = 0.98 before the event and 0.94 during it. That figure tests the classifier on stable surfaces, not the flood map.
  * **Software tests.** The 57 unit tests (24 numerical core, 33 retrieval and failure handling) are software tests on synthetic data or simulated failures, not scientific validation.

## 10. Limitations

* The method likely misses urban, under-vegetation and wind- or rain-roughened flooding, and produces some commission on look-alike surfaces (tank farms, beaches, lagoon-margin enclosures).
* A single snapshot at 06:29 WAT shows neither the maximum extent nor the duration; the peak hour is unknown.
* The baseline image may already contain water from earlier flash floods, and the choice of baseline changes *where* water is mapped.
* Exposure counts are sensitive to 10–20 m edge changes; the population is modelled.
* The DEM is a surface model, and building footprints and OSM are incomplete.
* The RTC processing was done by the data provider and not reproduced here.

Full details: [`docs/limitations.md`](docs/limitations.md).

## 11. Reproducibility

**Environment.** Developed and run with Python 3.13 on Windows 11 (no other platform tested). Dependencies are pinned in [`requirements.txt`](requirements.txt).

```bash
git clone <this-repo> && cd lagos-sentinel1-flood-mapping
python -m venv .venv
.venv\Scripts\activate            # Windows;  source .venv/bin/activate  on Linux/macOS
pip install -r requirements.txt
```

**Pipeline driver** (about 60–90 min; reads the Lagos window of 12 scenes remotely, and the cached crops use a few GB of disk):

```bash
python scripts/run_all.py
```

**Robust retrieval (added after a failed fresh-clone test).** A fresh-clone run stopped in `load_sentinel1_composite()` with `RasterioIOError: Read failed / _TIFFPartialReadStripArray: Cannot read offset/size for strile`. That message means GDAL could not read the tile-offset table of a remote COG through HTTP range requests. The usual causes are a truncated range response, throttling, or a signed URL that expired during a long run. The retrieval code now handles this as follows ([`src/retrieval.py`](src/retrieval.py), [`src/data_acquisition.py`](src/data_acquisition.py)):

* every attempt resolves the STAC item again, so the URL is freshly signed;
* each scene is read separately, with up to 5 attempts and exponential backoff (2, 4, 8, 16 s, jittered, capped at 60 s);
* the eight dry-season scenes are fixed in `config.DRY_BASELINE_ITEMS`. The run stops if STAC returns a different list. A scene that still fails after all attempts is named in the error, **no composite is written**, and the other scenes remain cached for the re-run;
* each scene is cached as a GeoTIFF crop on the analysis grid in `data/raw/s1_rtc_crops/`. The median is computed from those local crops, which holds the same pixels as the remote read, so the statistic is unchanged;
* all outputs are written as `<name>.part` and renamed only after they have been re-opened and checked. Any `*.part` file found at start-up is deleted;
* the composite gets a `dry_median_vv.provenance.json` (scene ids, sizes, sha256, URLs **without** tokens) and the scene ids are embedded in the GeoTIFF tags. Signed URLs and SAS tokens are removed from all log and error text, including lines that odc-loader and GDAL log themselves.

Fallback if remote range reads keep failing: set the mode to `"full"` (`load_sentinel1_composite(..., mode="full")`), which first downloads each complete provider RTC COG. The full VV files are about **2 GB each (about 16 GB for eight)**. This is the same provider product, not the original GRD.

`run_all.py` runs the steps below in order. On 29 December 2026 `python scripts/run_all.py` completed in a fresh clone of the repository on the author's machine. It covered data access, provenance verification (27 of 27 sampled windows identical), notebooks 01–05, 57 passing tests, the workflow diagram and the PDF. Some inputs were already cached in that clone by two earlier interrupted runs, and the run used the author's existing Python installation. This is therefore **not** a zero-cache, clean-environment or different-machine reproduction, which has not been demonstrated. The first fresh-clone attempt had failed in the dry-season composite, and a second in the building-footprint download; both led to the retrieval changes described above. The four levels of reproducibility (sampled provenance verification, cached-data reproducibility, fresh-clone pipeline execution, full clean-room reproduction) are set out in [`docs/data_provenance.md`](docs/data_provenance.md#8-reproducibility-status) and §18.4 of the report.

| Step | Command |
|---|---|
| Read Sentinel-1 RTC items remotely and cache them (anonymous Planetary Computer access, no account needed) | `python scripts/fetch_sentinel1.py` |
| Check cached rasters against the remote source | `python scripts/verify_provenance.py` |
| Download DEM, JRC, WorldCover, WorldPop, buildings, OSM | `python scripts/fetch_ancillary.py` |
| Execute notebooks 01–05 (all maps, figures, statistics) | `python scripts/build_notebooks.py` |
| Software unit tests on synthetic data (24) | `python -m pytest -q tests` |
| Workflow diagram | `python scripts/make_workflow_diagram.py` |
| PDF report (uses headless Edge/Chrome) | `python scripts/build_report.py docs/research_report.md reports/final_report.pdf` |

Every parameter (dates, thresholds, CRS, tile size) is in [`src/config.py`](src/config.py). The notebooks are authored as plain Python in `notebooks/src/` and executed into `notebooks/*.ipynb`, so their outputs can be read on GitHub.

**Optional Google Earth Engine alternative (never executed).** [`gee/flood_mapping_gee.py`](gee/flood_mapping_gee.py) implements a simplified version of the same logic on Earth Engine's `COPERNICUS/S1_GRD` (σ⁰). It has **never been run**: no Earth Engine credentials existed in the working environment, and no published number comes from it. To try it you need an Earth Engine-enabled Google Cloud project:

```bash
pip install earthengine-api
earthengine authenticate
python gee/flood_mapping_gee.py --project <your-cloud-project-id>
```

### Repository structure

```
├── README.md · LICENSE · CITATION.cff · requirements.txt
├── docs/          research_report.md · methodology.md · data_sources.md · limitations.md
│                  data_provenance.md · cv_project_description.md · interview_preparation.md
├── notebooks/     01_data_exploration … 05_validation_and_visualisation (.ipynb, executed)
│   └── src/       percent-format sources of the notebooks
├── src/           config · data_acquisition · preprocessing · flood_detection
│                  exposure_analysis · terrain_analysis · visualisation · raster_io
├── scripts/       fetch_sentinel1 · fetch_ancillary · verify_provenance · build_notebooks
│                  make_workflow_diagram · build_report · run_all
├── gee/           optional Earth Engine script (never executed)
├── data/          raw/ intermediate/ processed/ (only the small flood rasters/vectors are versioned) · reference/
├── outputs/       maps/ (10 maps + detail) · figures/ · statistics/ (CSV/JSON)
├── reports/       final_report.pdf
└── tests/         test_core.py (24 numerical tests) and test_retrieval.py (31 retry/download/failure tests), all synthetic
```

## 12. Future research

1. **Urban flood detection** with Sentinel-1 interferometric coherence (SLC data), which is sensitive to flooding between buildings.
2. **Multi-temporal baselines**, for example a per-pixel statistical model of rainy-season backscatter, to separate event water from seasonal wetting.
3. **Independent reference data**: geotagged crowdsourced photos, drone surveys or commercial very-high-resolution imagery, to enable a genuine accuracy assessment.
4. **Multi-event inventory** of all Sentinel-1 acquisitions during Lagos rain events since 2015, to move from single-event observation towards an empirical flood-frequency layer.
5. **Coupling with hydrodynamic or drainage models** to explain where water ponds and why.

## 13. Connecting Earth Observation, programming and decision-making

This project links three skill sets:
* **Earth Observation:** radar physics, speckle statistics, thresholding and change detection.
* **Programming:** a modular, unit-tested Python pipeline built on cloud-native STAC data access, with a recorded data provenance.
* **Decision-relevant geospatial analysis:** spatial overlap of buildings, roads and modelled population with detected water, summarised by administrative unit, with sensitivity ranges.

The most useful decision-making lesson is about what the data *cannot* show. A planner reading "109 buildings exposed" without the sensitivity and plausibility analyses would be misled twice. First, that number changes by a factor of two to three with 10–20 m edge shifts. Second, it describes only the water that the radar detected, not the urban flooding that was reported. Making those limits explicit is as important as the map itself.

## 14. Citation and licence

Code: MIT (see [`LICENSE`](LICENSE)). Data products derived from third-party datasets inherit their licences (CC BY 4.0, ODbL, Copernicus); see [`docs/data_sources.md`](docs/data_sources.md). To cite this work, see [`CITATION.cff`](CITATION.cff).

## Author

**Oryina Emmanuel Agber**, Lagos, Nigeria
Research interests: Geospatial Development, Earth Observation, Remote Sensing, Environmental Monitoring and Geospatial AI

*Independent research project; not peer-reviewed.*
