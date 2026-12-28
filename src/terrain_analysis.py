"""Terrain and proximity analysis of mapped inundation.

The Copernicus DEM GLO-30 is a *surface* model (X-band TanDEM-X): in built-up
Lagos it partly records building and tree heights rather than bare ground, so
elevation statistics describe the radar-observed surface, not hydraulic ground
level.  All results are descriptive associations, not causal attributions.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import ndimage


def slope_degrees(dem: np.ndarray, res_x: float, res_y: float | None = None) -> np.ndarray:
    """Slope (deg) with Horn's (1981) 3x3 finite-difference operator."""
    res_y = res_x if res_y is None else res_y
    z = np.asarray(dem, dtype="float64")
    zf = np.where(np.isfinite(z), z, np.nanmean(z))
    kx = np.array([[-1, 0, 1], [-2, 0, 2], [-1, 0, 1]], dtype="float64") / (8 * res_x)
    ky = np.array([[-1, -2, -1], [0, 0, 0], [1, 2, 1]], dtype="float64") / (8 * res_y)
    dzdx = ndimage.correlate(zf, kx, mode="nearest")
    dzdy = ndimage.correlate(zf, ky, mode="nearest")
    s = np.degrees(np.arctan(np.hypot(dzdx, dzdy)))
    s[~np.isfinite(z)] = np.nan
    return s.astype("float32")


def distance_to_mask(mask: np.ndarray, res: float) -> np.ndarray:
    """Euclidean distance (m) from every pixel to the nearest True pixel."""
    if not mask.any():
        return np.full(mask.shape, np.inf, dtype="float32")
    return (ndimage.distance_transform_edt(~mask) * res).astype("float32")


def describe(values: np.ndarray) -> dict:
    v = np.asarray(values, dtype="float64")
    v = v[np.isfinite(v)]
    if v.size == 0:
        return {"n": 0}
    q = np.percentile(v, [5, 25, 50, 75, 95])
    return {"n": int(v.size), "mean": v.mean(), "std": v.std(), "p05": q[0], "p25": q[1],
            "median": q[2], "p75": q[3], "p95": q[4]}


def compare_groups(values: np.ndarray, group: np.ndarray, domain: np.ndarray,
                   sample: int = 200_000, seed: int = 42) -> pd.DataFrame:
    """Descriptive statistics for ``values`` inside vs outside ``group`` in ``domain``.

    Also returns the probability of superiority A = P(X_flood < X_dry) estimated
    from a random sample (equivalent to the Mann-Whitney U / (n1 n2)).  Formal
    p-values are deliberately not reported: with millions of spatially
    autocorrelated pixels they would be meaninglessly small.
    """
    inside = domain & group & np.isfinite(values)
    outside = domain & ~group & np.isfinite(values)
    rows = [{"group": "inundated", **describe(values[inside])},
            {"group": "not inundated", **describe(values[outside])}]
    rng = np.random.default_rng(seed)
    a = values[inside]
    b = values[outside]
    if a.size and b.size:
        a = rng.choice(a, min(sample, a.size), replace=False)
        b = rng.choice(b, min(sample, b.size), replace=False)
        ranks = pd.Series(np.concatenate([a, b])).rank().to_numpy()
        u = ranks[: a.size].sum() - a.size * (a.size + 1) / 2
        p_sup = 1 - u / (a.size * b.size)  # P(flood value < dry value)
    else:
        p_sup = np.nan
    df = pd.DataFrame(rows)
    df["prob_inundated_lower"] = p_sup
    return df


def fraction_by_bins(values: np.ndarray, flood: np.ndarray, domain: np.ndarray, bins) -> pd.DataFrame:
    """Share of the domain mapped as inundated within each value bin."""
    sel = domain & np.isfinite(values)
    idx = np.digitize(values[sel], bins) - 1
    f = flood[sel]
    rows = []
    for i in range(len(bins) - 1):
        m = idx == i
        n = int(m.sum())
        rows.append({"bin_low": bins[i], "bin_high": bins[i + 1], "n_pixels": n,
                     "n_inundated": int(f[m].sum()),
                     "inundated_fraction": f[m].mean() if n else np.nan})
    df = pd.DataFrame(rows)
    df["share_of_all_inundation"] = df["n_inundated"] / max(df["n_inundated"].sum(), 1)
    return df
