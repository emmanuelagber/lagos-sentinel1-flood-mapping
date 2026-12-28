"""Flood-extent extraction from pre/post Sentinel-1 backscatter.

Method (see docs/methodology.md for the full justification):

1. **Open-water classification** of each date by thresholding speckle-filtered
   VV gamma0 (dB).  The threshold is estimated automatically with a
   *split-based* Otsu approach: the scene is divided into tiles, tiles whose
   histogram is clearly bimodal (Ashman's D > 2 and both classes well
   represented) are retained, and Otsu's method is applied to the pooled
   pixels of those tiles.  This follows the logic of Martinis et al. (2009)
   and Chini et al. (2017): Otsu fails on a whole-scene histogram where water
   is a small minority, but works on tiles that contain both classes.
2. **Change detection**: a pixel is *newly inundated* when it is water in the
   post-event image, not water in the pre-event image, and its VV backscatter
   decreased by more than a change threshold (default -3 dB).
3. **Masks**: JRC permanent water (occurrence >= 80 %) and slopes > 5 deg are
   excluded.
4. **Clean-up**: connected components smaller than the minimum mapping unit
   are removed.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import ndimage


# --------------------------------------------------------------------------
# Thresholding
# --------------------------------------------------------------------------

def otsu_threshold(values: np.ndarray, bins: int = 256, value_range=None) -> float:
    """Otsu (1979) threshold maximising between-class variance."""
    v = np.asarray(values, dtype="float64")
    v = v[np.isfinite(v)]
    if v.size < 2:
        raise ValueError("Not enough finite values for Otsu thresholding")
    hist, edges = np.histogram(v, bins=bins, range=value_range)
    centres = 0.5 * (edges[:-1] + edges[1:])
    w0 = np.cumsum(hist).astype("float64")
    w1 = w0[-1] - w0
    m = np.cumsum(hist * centres)
    with np.errstate(invalid="ignore", divide="ignore"):
        mu0 = m / w0
        mu1 = (m[-1] - m) / w1
        between = w0 * w1 * (mu0 - mu1) ** 2
    between[~np.isfinite(between)] = -1
    return float(centres[int(np.argmax(between))])


def ashman_d(values: np.ndarray, threshold: float) -> tuple[float, float]:
    """Ashman's D bimodality coefficient for the split at ``threshold``.

    Returns (D, fraction of values below threshold).  D > 2 indicates
    clearly separated modes (Ashman et al., 1994).
    """
    v = values[np.isfinite(values)]
    a, b = v[v < threshold], v[v >= threshold]
    if a.size < 10 or b.size < 10:
        return 0.0, a.size / max(v.size, 1)
    d = np.sqrt(2) * abs(a.mean() - b.mean()) / np.sqrt(a.var() + b.var())
    return float(d), a.size / v.size


@dataclass
class SplitOtsuResult:
    threshold: float
    n_tiles_total: int
    n_tiles_selected: int
    tile_thresholds: list
    selected_tiles: list  # (row0, col0) of selected tiles


def split_based_otsu(img_db: np.ndarray, tile: int = 256, min_valid: float = 0.9,
                     ad_min: float = 2.0, frac_range=(0.1, 0.9), max_tiles: int = 200,
                     value_range=(-35.0, 5.0)) -> SplitOtsuResult:
    """Split-based automatic threshold for SAR water mapping.

    Tiles are kept when they are mostly valid, bimodal (Ashman's D >=
    ``ad_min``) and each class occupies between ``frac_range`` of the tile.
    The ``max_tiles`` tiles with the highest D are pooled for a final Otsu.
    """
    rows, cols = img_db.shape
    cands = []
    n_total = 0
    for r0 in range(0, rows - tile + 1, tile):
        for c0 in range(0, cols - tile + 1, tile):
            t = img_db[r0:r0 + tile, c0:c0 + tile]
            fin = np.isfinite(t)
            if fin.mean() < min_valid:
                continue
            n_total += 1
            v = t[fin]
            thr = otsu_threshold(v, value_range=value_range)
            d, frac = ashman_d(v, thr)
            if d >= ad_min and frac_range[0] <= frac <= frac_range[1]:
                cands.append((d, r0, c0, thr))
    if not cands:
        raise RuntimeError("No bimodal tiles found; relax ad_min / frac_range")
    cands.sort(reverse=True)
    sel = cands[:max_tiles]
    pooled = np.concatenate([img_db[r:r + tile, c:c + tile].ravel() for _, r, c, _ in sel])
    thr = otsu_threshold(pooled, value_range=value_range)
    return SplitOtsuResult(thr, n_total, len(sel), [s[3] for s in sel], [(s[1], s[2]) for s in sel])


# --------------------------------------------------------------------------
# Classification and change detection
# --------------------------------------------------------------------------

def classify_water(img_db: np.ndarray, threshold: float) -> np.ndarray:
    """Boolean open-water mask (dark pixels).  NaN -> False."""
    with np.errstate(invalid="ignore"):
        return np.isfinite(img_db) & (img_db < threshold)


def remove_small_patches(mask: np.ndarray, min_pixels: int, connectivity: int = 8) -> np.ndarray:
    """Remove connected components with fewer than ``min_pixels`` pixels."""
    if min_pixels <= 1:
        return mask.copy()
    structure = np.ones((3, 3)) if connectivity == 8 else ndimage.generate_binary_structure(2, 1)
    lab, n = ndimage.label(mask, structure=structure)
    if n == 0:
        return mask.copy()
    sizes = np.bincount(lab.ravel())
    keep = sizes >= min_pixels
    keep[0] = False
    return keep[lab]


def detect_flood(pre_db: np.ndarray, post_db: np.ndarray, water_threshold_db: float,
                 change_threshold_db: float = -3.0, permanent_water: np.ndarray | None = None,
                 slope_deg: np.ndarray | None = None, slope_max: float = 5.0,
                 min_patch_pixels: int = 8, pre_threshold_db: float | None = None,
                 valid: np.ndarray | None = None) -> dict:
    """Change-detection flood mapping.  Returns a dict of boolean layers.

    ``flood``          final newly-inundated mask
    ``water_pre``      open water in pre-event image
    ``water_post``     open water in post-event image
    ``excluded_*``     pixels removed by each mask (for transparency)
    """
    pre_thr = water_threshold_db if pre_threshold_db is None else pre_threshold_db
    water_pre = classify_water(pre_db, pre_thr)
    water_post = classify_water(post_db, water_threshold_db)
    with np.errstate(invalid="ignore"):
        decrease = (post_db - pre_db) < change_threshold_db
    raw = water_post & ~water_pre & decrease
    if valid is not None:
        raw &= valid
    out = {"water_pre": water_pre, "water_post": water_post, "candidate": raw.copy()}
    flood = raw.copy()
    if permanent_water is not None:
        out["excluded_permanent"] = flood & permanent_water
        flood &= ~permanent_water
    if slope_deg is not None:
        steep = np.nan_to_num(slope_deg, nan=0.0) > slope_max
        out["excluded_slope"] = flood & steep
        flood &= ~steep
    cleaned = remove_small_patches(flood, min_patch_pixels)
    out["excluded_small"] = flood & ~cleaned
    out["flood"] = cleaned
    return out


# --------------------------------------------------------------------------
# Accuracy assessment
# --------------------------------------------------------------------------

def confusion_metrics(pred: np.ndarray, ref: np.ndarray) -> dict:
    """Binary confusion matrix and derived metrics (positive class = water/flood)."""
    pred = np.asarray(pred, bool).ravel()
    ref = np.asarray(ref, bool).ravel()
    tp = int(np.sum(pred & ref))
    tn = int(np.sum(~pred & ~ref))
    fp = int(np.sum(pred & ~ref))
    fn = int(np.sum(~pred & ref))
    n = tp + tn + fp + fn
    oa = (tp + tn) / n if n else np.nan
    precision = tp / (tp + fp) if (tp + fp) else np.nan
    recall = tp / (tp + fn) if (tp + fn) else np.nan
    f1 = 2 * precision * recall / (precision + recall) if (precision + recall) else np.nan
    iou = tp / (tp + fp + fn) if (tp + fp + fn) else np.nan
    pe = ((tp + fp) * (tp + fn) + (fn + tn) * (fp + tn)) / (n * n) if n else np.nan
    kappa = (oa - pe) / (1 - pe) if n and pe != 1 else np.nan
    return {"TP": tp, "FP": fp, "FN": fn, "TN": tn, "n": n, "overall_accuracy": oa,
            "precision": precision, "recall": recall, "f1": f1, "iou": iou, "kappa": kappa}


# --------------------------------------------------------------------------
# Reference (permanent) water and attribution of mapped inundation
# --------------------------------------------------------------------------
WORLDCOVER_WATER = 80


def reference_water(jrc_occurrence: np.ndarray, worldcover: np.ndarray | None = None,
                    occ_threshold: float = 80) -> np.ndarray:
    """Water that must not be reported as new inundation.

    JRC GSW occurrence >= ``occ_threshold`` (JRC GSW v1.3, Landsat 1984-2020, 30 m) OR ESA
    WorldCover 2021 class 80 "permanent water bodies" (10 m).  WorldCover
    adds lagoon surfaces that JRC records as intermittent (occurrence < 80 %)
    because floating vegetation or wind roughening periodically hides the
    water from optical/SAR sensors.
    """
    ref = np.asarray(jrc_occurrence) >= occ_threshold
    if worldcover is not None:
        ref |= np.asarray(worldcover) == WORLDCOVER_WATER
    return ref


def attribute_inundation(flood: np.ndarray, jrc_occurrence: np.ndarray, still_water_later: np.ndarray) -> np.ndarray:
    """Class codes for mapped inundation.

    0 not mapped; 1 never-water land (JRC occurrence 0), drained later;
    2 never-water land, still water later; 3 seasonal/intermittent water
    area (occurrence > 0), drained later; 4 seasonal area, still water later.
    """
    hist = np.asarray(jrc_occurrence) > 0
    out = np.zeros(flood.shape, dtype="uint8")
    out[flood & ~hist & ~still_water_later] = 1
    out[flood & ~hist & still_water_later] = 2
    out[flood & hist & ~still_water_later] = 3
    out[flood & hist & still_water_later] = 4
    return out
