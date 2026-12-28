"""Central configuration for the Lagos Sentinel-1 flood mapping workflow.

Every analytical parameter that affects a result is defined here so that the
whole analysis can be audited and re-run from a single place.  Values were
chosen on the basis of the archive search and literature documented in
``docs/methodology.md``.
"""
from __future__ import annotations

from pathlib import Path

# --------------------------------------------------------------------------
# Paths
# --------------------------------------------------------------------------
ROOT = Path(__file__).resolve().parents[1]
DATA_RAW = ROOT / "data" / "raw"
DATA_INT = ROOT / "data" / "intermediate"
DATA_PROC = ROOT / "data" / "processed"
OUT_MAPS = ROOT / "outputs" / "maps"
OUT_STATS = ROOT / "outputs" / "statistics"
OUT_FIGS = ROOT / "outputs" / "figures"
for _p in (DATA_RAW, DATA_INT, DATA_PROC, OUT_MAPS, OUT_STATS, OUT_FIGS):
    _p.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------------------------------
# Study area
# --------------------------------------------------------------------------
# Lagos State, Nigeria (geoBoundaries ADM1).  The search box is a generous
# envelope; the analysis is always clipped to the official boundary.
LAGOS_BBOX = (2.68, 6.35, 4.37, 6.72)  # lon_min, lat_min, lon_max, lat_max
GEOBOUNDARIES_API = "https://www.geoboundaries.org/api/current/gbOpen/NGA/{level}/"

# --------------------------------------------------------------------------
# Coordinate reference systems
# --------------------------------------------------------------------------
# Processing grid: UTM zone 31N (Lagos lies at 2.7-4.4 deg E, zone 31 = 0-6 deg E).
# This is the native grid of the Sentinel-1 RTC product, so no resampling of
# the SAR data is required.
CRS_PROC = "EPSG:32631"
# Equal-area CRS for every reported area: Lambert Azimuthal Equal Area
# centred on Lagos.
CRS_EQUAL_AREA = "+proj=laea +lat_0=6.5 +lon_0=3.5 +x_0=0 +y_0=0 +ellps=WGS84 +units=m +no_defs"
CRS_GEO = "EPSG:4326"
RESOLUTION = 10  # metres; pixel spacing of the RTC product (native radar resolution ~20 x 22 m)

# --------------------------------------------------------------------------
# Flood event and Sentinel-1 acquisitions (verified against the archive, see
# outputs/statistics/sentinel1_acquisitions_*.csv)
# --------------------------------------------------------------------------
EVENT_NAME = "Lagos flash flood, 28 June - 1 July 2026"
EVENT_RAIN_START = "2026-06-28"
EVENT_PEAK = "2026-06-30"   # documented main flood DAY (press); the peak hour is not known

STAC_URL = "https://planetarycomputer.microsoft.com/api/stac/v1"
S1_COLLECTION = "sentinel-1-rtc"
S1_RELATIVE_ORBIT = 95          # descending track covering central/eastern Lagos
S1_ORBIT_STATE = "descending"
S1_PLATFORM = "sentinel-1d"

# Single-date acquisitions on the same track and sensor (exact repeat geometry)
PRE_DATE = "2026-06-18"     # S1D, 12 days before the documented flood day
POST_DATE = "2026-06-30"    # S1D, 05:29 UTC = 06:29 WAT, on the documented main flood day (peak hour unknown)
RECESSION_DATE = "2026-07-12"  # S1D, 12 days after the documented flood day
PRE_ALT_DATE = "2026-06-23"    # S1A, same track, 7 days before the documented flood day (alternative baseline)

# Dry-season reference composite (same track) used as an alternative baseline
DRY_BASELINE_WINDOW = "2025-12-01/2026-02-28"  # Harmattan dry season
# The eight scenes the dry-season median is intended to use (S1A, relative orbit 95).
# The pipeline stops if the catalogue returns a different list, instead of silently
# computing a median from fewer (or other) scenes.
DRY_BASELINE_ITEMS = (
    "S1A_IW_GRDH_1SDV_20251201T053006_20251201T053035_062117_07C5F6_rtc",
    "S1A_IW_GRDH_1SDV_20251213T053005_20251213T053034_062292_07CCCD_rtc",
    "S1A_IW_GRDH_1SDV_20251225T053004_20251225T053033_062467_07D394_rtc",
    "S1A_IW_GRDH_1SDV_20260106T053003_20260106T053032_062642_07DA5A_rtc",
    "S1A_IW_GRDH_1SDV_20260118T053002_20260118T053031_062817_07E115_rtc",
    "S1A_IW_GRDH_1SDV_20260130T053001_20260130T053030_062992_07E75C_rtc",
    "S1A_IW_GRDH_1SDV_20260211T053000_20260211T053029_063167_07EDE4_rtc",
    "S1A_IW_GRDH_1SDV_20260223T053000_20260223T053029_063342_07F48B_rtc",
)

# --------------------------------------------------------------------------
# Flood-detection parameters (defaults; sensitivity tested in notebook 03)
# --------------------------------------------------------------------------
SPECKLE_FILTER_SIZE = 5          # Lee filter window (pixels)
OTSU_TILE_SIZE = 256             # pixels, for split-based (bimodal tile) Otsu
CHANGE_THRESHOLD_DB = -3.0       # post - pre VV difference indicating new water
SLOPE_MAX_DEG = 5.0              # exclude steeper terrain (radar shadow / unlikely ponding)
JRC_PERMANENT_OCCURRENCE = 80    # % occurrence (JRC GSW v1.3, 1984-2020) above which water is "permanent"
MIN_PATCH_PIXELS = 8             # 8 px * 100 m2 = 800 m2 minimum mapping unit
THRESHOLD_SENSITIVITY_DB = [-1.0, -0.5, 0.0, 0.5, 1.0]  # offsets applied to Otsu VV threshold
CHANGE_SENSITIVITY_DB = [-2.0, -3.0, -4.0, -5.0]
