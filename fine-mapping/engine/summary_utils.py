"""Shared functions of the summary scripts (lambda* and k* tables, MAF-weighted quantiles)."""
import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from finemap_summary import lam_at  # noqa: E402

CL = ["0.01-0.05", "0.05-0.10", "0.10-0.20", "0.20-0.50"]
GROUPS = ["all"] + CL
wlab = lambda x: "itself" if x == 0 else f"±{int(x) // 1000} kb"
WIN = [wlab(x) for x in (0, 5e3, 1e4, 2.5e4, 5e4, 1e5)]


def star_table(P, grid, cls, w, xs, rng, boot=200, grid_max=1e4, p=0.9, ref=30.0):
    """lambda* (or k*) per MAF group (all = class-weighted with w, then the 4 classes) and window.
    star = grid value at which the share with E[P_X] >= p reaches 0.5 (log-linear interpolation; inf = not reached);
    CI = 2.5/97.5 percentiles of `boot` resamples of causal variants within MAF class (NaN when > 2.5% of the
    resamples do not reach 0.5); ceiling = 1 - share at grid_max; share_ref = share at grid value `ref` (log-linear).
    Returns (rows, shares) with shares[g, grid, window] on the kept grid."""
    keep = grid <= grid_max * (1 + 1e-9)
    B, grid = P[:, keep, :] >= p, grid[keep]
    idx = [np.where(cls == k)[0] for k in range(4)]
    nx = B.shape[2]

    def shares(ii):
        c = np.stack([B[i].mean(axis=0) for i in ii])
        return np.concatenate([np.tensordot(w, c, axes=1)[None], c])

    s = shares(idx)
    bt = np.full((boot, 5, nx), np.nan)
    for b in range(boot):
        sb = shares([rng.choice(i, len(i)) for i in idx])
        bt[b] = [[lam_at(grid, sb[g, :, x], 0.5) for x in range(nx)] for g in range(5)]
    rows = []
    for g, gname in enumerate(GROUPS):
        for x in range(nx):
            bb = bt[:, g, x]
            fin = np.isfinite(bb)
            lo, hi = np.percentile(bb[fin], [2.5, 97.5]) if fin.mean() >= 0.975 else (np.nan, np.nan)
            rows.append({"maf_class": gname, "window": wlab(xs[x]), "window_kb": int(xs[x]) // 1000,
                         "star": lam_at(grid, s[g, :, x], 0.5), "ci_lo": lo, "ci_hi": hi, "ceiling": 1 - s[g, -1, x],
                         "share_ref": float(np.interp(np.log(ref), np.log(grid), s[g, :, x])),
                         "n_causal": len(cls) if g == 0 else len(idx[g - 1])})
    return rows, s, grid


def wq(v, cls, w, q, sel=None):
    """quantile of v over causal variants; sel None = all MAF classes, weighted by the class shares w.
    NaN values are dropped; +inf is kept (e.g. N_bg of a variant with no background)"""
    ok = ~np.isnan(v)
    v, cls = v[ok], cls[ok]
    if sel is not None:
        return float(np.quantile(v[cls == sel], q))
    wt = np.array([w[c] / max((cls == c).sum(), 1) for c in range(4)])[cls]
    o = np.argsort(v)
    return float(v[o][min(np.searchsorted(np.cumsum(wt[o]) / wt.sum(), q), len(v) - 1)])


def wshare(b, cls, w, sel=None):
    """share of causal variants with b True (class-weighted for sel None)"""
    if sel is not None:
        return float(b[cls == sel].mean())
    return float(sum(w[c] * b[cls == c].mean() for c in range(4)))


LG = {"pig": 2.266e6, "cattle": 2.489e6, "human": 2.875e6}    # autosomal assembly length, kb


def qbg_from_ldfar(z, sp):
    """q_bg/h2 per causal variant from an engine/ldscore_far.py output:
    variants at least 2 Mb from a chromosome end; near = exact +-2 Mb bias-adjusted score minus floor, at local density
    (kb = 4000 * count / m(+-2 Mb)); far = sum over bands of len_B * (mean_B - floor); whole = near + max(far, 0)."""
    fl = float(z["inter_r2adj"].mean())
    k = z["end_dist"] >= 2_000_000
    near_cnt = z["l_adj_2Mb"][k] - fl * (z["m_2Mb"][k] - 1)
    near_kb = 4000 * near_cnt / z["m_2Mb"][k]
    mean = np.nan_to_num(z["mean"][k][:, 1:], nan=0.0)          # empty pool band (band length ~0 near an end)
    band_kb = z["len_kb"][k][:, 1:] * (mean - fl)
    far_kb = band_kb.sum(1)
    return {"keep": k, "cls": z["cls"][k], "floor": fl, "near_cnt": near_cnt, "near_kb": near_kb, "mean": mean,
            "band_kb": band_kb, "far_kb": far_kb, "q_whole": (near_kb + np.maximum(far_kb, 0)) / LG[sp],
            "q_2mb": near_kb / LG[sp], "share_far": far_kb / (near_kb + far_kb)}
