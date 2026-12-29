# CV project description

*Wording for CVs and application forms. Every statement below is supported by files in this repository. Keep the qualifiers ("detected", "spatial overlap", "not peer-reviewed"), because reviewers with remote-sensing experience will look for them.*

## Short version (CV entry, about 90 words)

**Sentinel-1 SAR-Based Surface-Water Change Detection and Spatial Exposure Assessment During the June 2026 Lagos Flood Event** (independent research project, 2026; not peer-reviewed)
Built an open Python workflow that detects new open surface water from Sentinel-1 RTC imagery. The imagery was provider-processed and accessed remotely from Microsoft Planetary Computer. Applied the workflow to the June 2026 Lagos flood using an image from the documented flood day. Implemented speckle filtering, split-based Otsu thresholding and change detection. Assessed the spatial overlap of buildings, roads and modelled population with the mapped water, with sensitivity ranges. Documented data provenance and uncertainty. Produced 10 maps, a report and a unit-tested repository.

## Bullet version (for a projects section)

**Sentinel-1 SAR Surface-Water Change Detection and Exposure Assessment: Lagos State, Nigeria** · Python, STAC, odc-stac, xarray, rasterio, GeoPandas · 2026 · independent, not peer-reviewed
- **Event selection.** Screened three documented Lagos flood events against the Sentinel-1 archive. Selected June 2026, the only event with an image (Sentinel-1D, 06:29 local time) on the documented main flood day.
- **Data and processing.** Used provider-processed Sentinel-1 RTC γ⁰ (Microsoft Planetary Computer, derived from GRD), accessed remotely via STAC. Recorded item IDs, verified the cached data against the source, and documented the processing history. Implemented Lee filtering, split-based Otsu thresholding and change detection, with permanent-water, slope and minimum-patch masks, on a 10 m grid over 3,433 km².
- **Results with uncertainty.** Mapped 6.1 km² of new open surface water (3.2–9.6 km² across 20 threshold settings). Showed that the baseline choice dominates locational uncertainty: an alternative baseline gave a similar area but low spatial agreement (Jaccard 0.21).
- **Exposure.** Quantified spatial overlap with building footprints (109; 92–165 under 20 m edge shifts), roads (4.8 km) and modelled population (1,139; 190–10,555 by estimator). Reported these as overlaps, not impacts.
- **Validation design.** No contemporaneous flood reference existed, so no flood accuracy was claimed. Instead used a classifier test on stable water and land, sensitivity analysis, VV/VH and temporal consistency, and a press-report plausibility check. The plausibility check found almost no detected water near reported urban flooding; this is presented as an observation with candidate explanations.
- **Deliverables.** A modular repository with executed notebooks, 57 software unit tests (synthetic data and simulated failures), 10 maps and a research report.

## One-sentence version (motivation letter or application form)

I designed and carried out an independent Sentinel-1 radar study of the June 2026 Lagos flood. It ran from event selection and change detection to exposure analysis, uncertainty assessment and a documented, open Python repository. It taught me as much about the limits of satellite observation in dense cities, and about stating evidence precisely, as about the strengths of SAR.

## Phrases to avoid (not supported by the evidence)

| Avoid | Use instead |
|---|---|
| "mapped the flood extent" / "flood inundation map of Lagos" | "detected new open surface water at one overpass" |
| "acquired during / at the peak of the flood", "0.5 h from peak" | "acquired on the documented main flood day (06:29 local time)" |
| "downloaded and processed Sentinel-1 GRD data" | "used provider-processed Sentinel-1 RTC imagery accessed remotely from Microsoft Planetary Computer" |
| "people / buildings affected" | "spatial overlap with modelled population / building footprints" |
| "validated" / "accurate" / "23 tests validate the method" | "software unit tests on synthetic data; no flood accuracy could be assessed" |
| "proved that SAR cannot see urban floods" | "observed almost no detected water near reported urban flooding, consistent with known SAR limits" |
| "fully reproducible" | "documented and re-executable; the pipeline completed in a fresh clone with partly cached inputs; clean-room reproduction not yet demonstrated" |
| "used Google Earth Engine" | (do not mention GEE as used; the script was never executed) |

## Skills demonstrated

| Area | Evidence in this project |
|---|---|
| Earth Observation / SAR | RTC γ⁰ backscatter, speckle statistics (ENL), native resolution versus pixel spacing, Otsu/split-based thresholding, change detection, VV/VH comparison, urban SAR scattering mechanisms |
| Geospatial programming | Python package (`src/`), cloud-native STAC access (Planetary Computer, odc-stac, dask), raster/vector processing (rasterio, GeoPandas, Shapely, pyproj), unit tests (pytest), provenance verification script |
| Spatial analysis | Equal-area area computation, zonal statistics by LGA and land cover, population exposure with multiple estimators, network-length exposure, positional and definitional sensitivity, terrain metrics |
| Research judgement | Defensible event selection; iteration log with a physically justified correction; refusal to report unsupported accuracy figures; correction of its own earlier errors after an audit (timing claim, dataset version, overlap metric) |
| Communication | 10 maps, a structured report with APA references, a README for non-specialists, a data-provenance record |
