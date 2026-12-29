# Data sources

All inputs are public. None are redistributed in this repository: `scripts/fetch_sentinel1.py` and `scripts/fetch_ancillary.py` read them from their providers and cache them in `data/raw` and `data/intermediate`. For the Sentinel-1 provenance record (item IDs, execution history, verification against the remote source), see [`data_provenance.md`](data_provenance.md). The only exceptions are small derived vector outputs and the geocoded reference table. Access dates: 28 December 2026.

| # | Dataset | Version / date | Resolution | Access | Licence | Used for |
|---|---|---|---|---|---|---|
| 1 | Sentinel-1 RTC γ⁰: provider-processed (Catalyst/PCI for Microsoft) from Copernicus Sentinel-1 IW GRD-HD; **accessed remotely**, original GRD not downloaded | items listed below | 10 m pixel spacing (≈20 × 22 m native resolution) | Microsoft Planetary Computer STAC, collection `sentinel-1-rtc`, read with odc-stac; cached locally | Copernicus Sentinel data: free, full and open (EU/ESA). RTC processing: Catalyst/PCI, provided under the Planetary Computer terms | Flood detection |
| 2 | geoBoundaries gbOpen, Nigeria ADM1 and ADM2 | boundary ID `NGA-ADM1-27671186` and `NGA-ADM2-84004449`; source GRID3; boundary year 2022 | vector | geoboundaries.org API | CC BY 4.0 | Study area, LGA statistics |
| 3 | Copernicus DEM GLO-30 | GLO-30 tiles as served by Planetary Computer (`cop-dem-glo-30`); TanDEM-X acquisitions 2011–2015 | 30 m (bilinear to 10 m) | Planetary Computer `cop-dem-glo-30` | Copernicus DEM licence (free use with attribution) | Slope mask, terrain analysis |
| 4 | JRC Global Surface Water (Pekel et al., 2016) | **v1.3, 1984–2020** (tile `0E_10Nv1_3_2020`) | 30 m (nearest to 10 m) | Planetary Computer `jrc-gsw` | CC BY 4.0 (© EC JRC/Google) | Reference water, historical water frequency, classifier validation |
| 5 | ESA WorldCover (Zanaga et al., 2022) | 2021, v200 | 10 m | Planetary Computer `esa-worldcover` | CC BY 4.0 | Reference water (class 80), land-cover breakdown, classifier validation |
| 6 | WorldPop Global2 population, constrained | R2025A v1, reference year 2025 | 3 arc-seconds (≈92 m) | data.worldpop.org | CC BY 4.0 | Population exposure |
| 7 | Microsoft Global ML Building Footprints | dataset as served on 28 Dec 2026 (imagery dates vary) | vector | minedbuildings.z5.web.core.windows.net (quadkeys 122220231, 122220320, 122220321, 122220330) | ODbL 1.0 | Building exposure |
| 8 | OpenStreetMap highways | Overpass API snapshot, 28 Dec 2026 | vector | Overpass via OSMnx | ODbL 1.0 (© OpenStreetMap contributors) | Road exposure |
| 9 | Landsat 8/9 Collection 2 L2, Sentinel-2 L2A (metadata/QA only) | 25 Jun – 10 Jul 2026 | 30 m / 10 m | Planetary Computer | public domain (USGS) / Copernicus open | Search for an optical validation reference (none usable, see report §13) |
| 10 | Press reports of the event | Vanguard and Premium Times via AllAfrica, 1–2 Jul 2026 | text | allafrica.com | copyright of publishers (cited only) | Event documentation, plausibility check |
| 11 | Place-name geocodes | OSM Nominatim, 28 Dec 2026 | point | nominatim.openstreetmap.org | ODbL 1.0 | Plausibility check (`data/reference/reported_flood_locations.csv`) |

## Sentinel-1 items used

STAC item IDs in `sentinel-1-rtc` (the GRD product name plus `_rtc`). All are IW, VV+VH, descending, relative orbit 95, RTC γ⁰ linear power.

| Role | STAC item ID | Acquisition (UTC) | Platform | Absolute orbit |
|---|---|---|---|---|
| Pre-event | `S1D_IW_GRDH_1SDV_20260618T052918_20260618T052940_003286_005C0A_rtc` | 2026-06-18 05:29:29 | Sentinel-1D | 3286 |
| **Post-event (documented flood day)** | `S1D_IW_GRDH_1SDV_20260630T052917_20260630T052946_003461_0061CA_rtc` | 2026-06-30 05:29:31 | Sentinel-1D | 3461 |
| Recession | `S1D_IW_GRDH_1SDV_20260712T052918_20260712T052947_003636_0067B4_rtc` | 2026-07-12 05:29:32 | Sentinel-1D | 3636 |
| Alternative pre-event | `S1A_IW_GRDH_1SDV_20260623T052957_20260623T053026_065092_083464_rtc` | 2026-06-23 05:30:12 | Sentinel-1A | 65092 |
| Dry-season baseline | VV median of 8 Sentinel-1A items, 1 Dec 2025 – 23 Feb 2026 (IDs in [`data_provenance.md`](data_provenance.md) and `outputs/statistics/sentinel1_provenance.csv`) | 05:30 each | Sentinel-1A | 62117–63342 |

The complete acquisition record over Lagos for January–August 2026 is in `outputs/statistics/sentinel1_acquisitions_2026_jan_aug.csv`.

## Known limitations of each source

* **Sentinel-1 RTC.** The RTC processing was done by the provider and was not reproduced here; reproduction depends on Planetary Computer continuing to serve the same items. Terrain flattening uses GLO-30 (a surface model). In dense high-rise areas it cannot remove layover, shadow or double bounce. The descending track 95 swath does not cover about 75% of Badagry LGA.
* **geoBoundaries / GRID3 ADM2.** These are administrative, not hydrological, units. The ADM1 polygon includes lagoon surfaces, which inflate the state area (3,763 km²) relative to land area.
* **Copernicus DEM.** It is a digital surface model: building and canopy heights are included. Vertical accuracy is metre-scale, which is coarse relative to Lagos's relief of a few tens of metres. There is no hydrological conditioning.
* **JRC GSW v1.3.** It ends in 2020 and is 30 m. Water obscured by floating vegetation or wind is recorded as non-water, so lagoon surfaces can appear "intermittent". It does not reflect recent land reclamation.
* **ESA WorldCover 2021.** Overall accuracy is about 76.7% globally (Zanaga et al., 2022). The built-up class is reliable, but wetland/grassland boundaries are uncertain.
* **WorldPop 2025.** A modelled (random-forest dasymetric) disaggregation of projected census totals (Stevens et al., 2015). It is not a count. Constrained versions allocate people only to cells detected as built. Population estimates for Lagos from different sources vary widely.
* **Microsoft footprints.** Machine-learned from imagery of varying date. They omit buildings under dense canopy, very small or informal structures, and recent construction. About 1.14 million footprints fall inside Lagos State.
* **OpenStreetMap.** Completeness varies by neighbourhood (Haklay, 2010). The data are centrelines without width, and service roads may be partly missing.
