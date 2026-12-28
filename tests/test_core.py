"""Unit tests for the numerical core of the workflow (no network access)."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src import preprocessing as P  # noqa: E402
from src import flood_detection as F  # noqa: E402
from src import terrain_analysis as T  # noqa: E402
from src import exposure_analysis as E  # noqa: E402


# ------------------------------------------------------------- dB conversion
def test_db_roundtrip():
    x = np.array([1e-4, 0.01, 0.1, 1.0, 3.0])
    assert np.allclose(P.db_to_lin(P.lin_to_db(x)), x)


def test_db_known_values():
    assert np.allclose(P.lin_to_db(np.array([1.0, 0.1, 0.01])), [0.0, -10.0, -20.0])


def test_db_nonpositive_is_nan():
    out = P.lin_to_db(np.array([0.0, -1.0, 1.0]))
    assert np.isnan(out[0]) and np.isnan(out[1]) and out[2] == 0.0


def test_change_db_equals_log_ratio():
    pre, post = 0.2, 0.02
    assert np.isclose(P.change_db(P.lin_to_db(np.array([pre])), P.lin_to_db(np.array([post])))[0], -10.0)


# ------------------------------------------------------------- speckle filter
def test_lee_filter_reduces_speckle_and_preserves_mean():
    rng = np.random.default_rng(0)
    truth = np.full((200, 200), 0.1)
    speckled = truth * rng.gamma(4.4, 1 / 4.4, truth.shape)  # ENL 4.4 like the RTC product
    out = P.lee_filter(speckled, size=5)
    assert abs(np.nanmean(out) - 0.1) < 0.005
    assert np.nanstd(out) < 0.5 * np.std(speckled)


def test_lee_filter_preserves_nan():
    img = np.ones((50, 50))
    img[10:20, 10:20] = np.nan
    out = P.lee_filter(img, 5)
    assert np.isnan(out[15, 15]) and np.isfinite(out[30, 30])


def test_lee_filter_preserves_edges_better_than_boxcar():
    rng = np.random.default_rng(1)
    truth = np.where(np.arange(200)[None, :] < 100, 0.005, 0.2) * np.ones((200, 1))
    img = truth * rng.gamma(4.4, 1 / 4.4, truth.shape)
    from scipy.ndimage import uniform_filter
    lee = P.lee_filter(img, 7)
    box = uniform_filter(img, 7)
    err_lee = np.abs(lee[:, 95:105] - truth[:, 95:105]).mean()
    err_box = np.abs(box[:, 95:105] - truth[:, 95:105]).mean()
    assert err_lee <= err_box * 1.05


# ------------------------------------------------------------- thresholding
def _bimodal(n=100_000, seed=0):
    rng = np.random.default_rng(seed)
    return np.concatenate([rng.normal(-22, 1.5, n // 3), rng.normal(-8, 2.0, 2 * n // 3)])


def test_otsu_separates_modes():
    t = F.otsu_threshold(_bimodal())
    assert -19 < t < -11


def test_ashman_d_detects_bimodality():
    v = _bimodal()
    d, frac = F.ashman_d(v, F.otsu_threshold(v))
    assert d > 2 and 0.25 < frac < 0.4
    uni = np.random.default_rng(2).normal(-10, 2, 10000)
    d2, _ = F.ashman_d(uni, F.otsu_threshold(uni))
    assert d2 < d


def test_split_based_otsu_on_synthetic_scene():
    rng = np.random.default_rng(3)
    img = rng.normal(-8, 2, (1024, 1024))
    img[:, :300] = rng.normal(-22, 1.5, (1024, 300))  # a "lagoon" on the left
    res = F.split_based_otsu(img, tile=256)
    assert res.n_tiles_selected >= 1
    assert -19 < res.threshold < -11


def test_remove_small_patches():
    m = np.zeros((20, 20), bool)
    m[1:3, 1:3] = True      # 4 px
    m[10:15, 10:15] = True  # 25 px
    out = F.remove_small_patches(m, 8)
    assert not out[1, 1] and out[12, 12] and out.sum() == 25


def test_detect_flood_logic():
    pre = np.full((10, 10), -8.0)
    post = pre.copy()
    post[2:6, 2:6] = -20.0      # new water, 16 px
    pre[7:9, 7:9] = -21.0       # permanent water
    post[7:9, 7:9] = -21.5
    perm = np.zeros((10, 10), bool)
    perm[7:9, 7:9] = True
    slope = np.zeros((10, 10))
    slope[2, 2] = 10.0          # one steep pixel inside the new water
    res = F.detect_flood(pre, post, water_threshold_db=-15, change_threshold_db=-3,
                         permanent_water=perm, slope_deg=slope, min_patch_pixels=4)
    assert res["flood"].sum() == 15
    assert not res["flood"][7:9, 7:9].any()
    assert res["water_pre"][7:9, 7:9].all()


def test_confusion_metrics():
    pred = np.array([1, 1, 0, 0, 1, 0], bool)
    ref = np.array([1, 0, 0, 1, 1, 0], bool)
    m = F.confusion_metrics(pred, ref)
    assert (m["TP"], m["FP"], m["FN"], m["TN"]) == (2, 1, 1, 2)
    assert np.isclose(m["precision"], 2 / 3) and np.isclose(m["recall"], 2 / 3)
    assert np.isclose(m["iou"], 0.5) and np.isclose(m["overall_accuracy"], 4 / 6)


# ------------------------------------------------------------- terrain
def test_slope_of_inclined_plane():
    res = 10.0
    x = np.arange(50) * res
    dem = np.tile(x * np.tan(np.radians(10)), (50, 1))
    s = T.slope_degrees(dem, res)
    assert np.allclose(s[5:-5, 5:-5], 10.0, atol=1e-6)


def test_distance_to_mask():
    m = np.zeros((5, 5), bool)
    m[0, 0] = True
    d = T.distance_to_mask(m, 10.0)
    assert d[0, 0] == 0 and np.isclose(d[0, 3], 30.0) and np.isclose(d[3, 4], 50.0)


def test_fraction_by_bins():
    vals = np.array([[0.5, 1.5], [2.5, 3.5]])
    flood = np.array([[True, False], [True, True]])
    dom = np.ones_like(flood)
    df = T.fraction_by_bins(vals, flood, dom, [0, 2, 4])
    assert list(df["n_inundated"]) == [1, 2]
    assert np.isclose(df["inundated_fraction"].iloc[0], 0.5)


# ------------------------------------------------------------- exposure / area
def test_area_correction_is_small_in_lagos():
    from affine import Affine
    tr = Affine(10, 0, 466490, 0, -10, 740850)
    corr = E.pixel_area_correction(tr, (3699, 18507), "EPSG:32631")
    assert 0.998 < corr.min() <= corr.max() < 1.002


def test_mask_area():
    m = np.ones((100, 100), bool)  # 1 km x 1 km at 10 m
    assert np.isclose(E.mask_area_km2(m, 10.0), 1.0)


def test_population_exposure():
    pop = np.array([[100.0, 50.0], [10.0, np.nan]])
    frac = np.array([[0.5, 0.0], [1.0, 0.2]])
    r = E.population_exposure(pop, frac)
    assert np.isclose(r["exposed_areal_weighted"], 60.0)
    assert np.isclose(r["exposed_any_overlap"], 110.0)
    assert np.isclose(r["exposed_majority_cell"], 110.0)
    assert r["exposed_majority_cell"] <= r["exposed_any_overlap"]


def test_flood_fraction_on_grid_aggregates():
    from affine import Affine
    fine = np.zeros((20, 20), bool)
    fine[:10, :10] = True
    prof = {"height": 2, "width": 2, "transform": Affine(100, 0, 0, 0, -100, 200), "crs": "EPSG:32631"}
    frac = E.flood_fraction_on_grid(fine, Affine(10, 0, 0, 0, -10, 200), "EPSG:32631", prof)
    assert np.allclose(frac, [[1, 0], [0, 0]])


def test_lee_blockwise_matches_single_block():
    rng = np.random.default_rng(5)
    img = (0.1 * rng.gamma(4.4, 1 / 4.4, (1300, 300))).astype("float32")
    img[100:140, 50:80] = np.nan
    a = P.lee_filter(img, 5, enl=4.4, block_rows=10_000)
    b = P.lee_filter(img, 5, enl=4.4, block_rows=256)
    assert np.allclose(a, b, equal_nan=True, atol=1e-6)


def test_reference_water_union():
    occ = np.array([[90, 10], [0, 50]])
    wc = np.array([[10, 80], [50, 90]])
    ref = F.reference_water(occ, wc)
    assert ref.tolist() == [[True, True], [False, False]]
    assert F.reference_water(occ).tolist() == [[True, False], [False, False]]


def test_attribute_inundation_codes():
    flood = np.array([True, True, True, True, False])
    occ = np.array([0, 0, 30, 30, 0])
    still = np.array([False, True, False, True, True])
    assert F.attribute_inundation(flood, occ, still).tolist() == [1, 2, 3, 4, 0]


def test_mask_to_polygons_valid_and_area_preserving():
    # two diagonal pixels touching at a corner (8-connected) produce a self-touching ring
    from rasterio.transform import from_origin
    m = np.zeros((6, 6), bool)
    m[1:3, 1:3] = True
    m[3:5, 3:5] = True
    m[2, 4] = True
    tr = from_origin(500000, 750000, 10, 10)
    g = E.mask_to_polygons(m, tr, "EPSG:32631")
    assert g.geometry.is_valid.all()
    assert abs(g.geometry.area.sum() - m.sum() * 100) < 1e-6
