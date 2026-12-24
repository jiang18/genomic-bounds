#!/usr/bin/env python3
"""Long-range (beyond +-2 Mb) LD scores of the simulated causal variants by sparse sampling (for the background PVE).

For each chromosome, a random pool of K variants (all MAF >= 1% variants of the population are eligible; nested
subset of the first 5,000 for the K sensitivity) is correlated with every causal variant on that chromosome.
For causal variant i and distance band B (|pos_j - pos_i| in (a, b]):
  M_B    = exact number of variants in the band (both sides; from all positions),
  mean_B = mean bias-adjusted r~2 = r2 - (1 - r2)/(n - 2) over pool variants in the band (SE from the sample),
  S_B    = M_B * mean_B   (estimate of the band's bias-adjusted LD score, a count),
  len_B  = band length in kb actually covered by the chromosome (both sides; for uniform-per-bp q_bg:
           kb-equivalent of the band = len_B * mean_B).
Bands: validation 250 kb-2 Mb (compared with the exact score from engine/ldscore_windows.py), and 2-5, 5-10,
10-20 Mb and > 20 Mb (to the chromosome end).
Between-chromosome control: mean r~2 over random pairs of pool variants on different chromosomes (noise floor).
Usage: ldscore_far.py --npz run.npz --ldw ldscore/run.npz --bed-pattern 'dir/grp_chr{c}' --chroms 1-18
                      --out out.npz [--complete-only] [--pool 20000] [--seed 1] [--inter-pairs 100000]
"""
import argparse
import os
import sys
import time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from finemap_sim import read_bed, standardize  # noqa: E402
from ldscore_windows import causal_rows  # noqa: E402

BANDS = [(250e3, 2e6), (2e6, 5e6), (5e6, 10e6), (10e6, 20e6), (20e6, np.inf)]
BNAME = ["0.25-2Mb", "2-5Mb", "5-10Mb", "10-20Mb", ">20Mb"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--npz", required=True); ap.add_argument("--ldw", required=True)
    ap.add_argument("--bed-pattern", required=True); ap.add_argument("--chroms", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--complete-only", action="store_true")
    ap.add_argument("--pool", type=int, default=20000); ap.add_argument("--pool-small", type=int, default=5000)
    ap.add_argument("--inter-per-chr", type=int, default=1000); ap.add_argument("--inter-pairs", type=int, default=100000)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    z, w = np.load(a.npz), np.load(a.ldw)
    assert (z["pos"] == w["pos"]).all() and (z["chr"] == w["chr"]).all(), "causal lists differ"
    chrs, poss, mafs = z["chr"], z["pos"], z["maf"]
    nc, nb = len(chrs), len(BANDS)
    out = {k: np.full((nc, nb), np.nan) for k in ["M", "k", "mean", "se", "len_kb", "k_small", "mean_small", "se_small"]}
    m_chr, len_chr, inter_G = {}, {}, {}
    n = None
    lo_c, hi_c = (int(v) for v in a.chroms.split("-"))
    for c in range(lo_c, hi_c + 1):
        t0 = time.time()
        G, pos = read_bed(a.bed_pattern.format(c=c), a.complete_only)
        n = G.shape[1]
        m_chr[c], len_chr[c] = len(pos), (pos[-1] - pos[0]) / 1000
        perm = rng.permutation(len(pos))
        pool = np.sort(perm[:a.pool]); small = np.isin(pool, perm[:a.pool_small])
        Gp = standardize(G[pool])
        inter_G[c] = Gp[rng.choice(len(pool), min(a.inter_per_chr, len(pool)), replace=False)]
        rows = np.nonzero(chrs == c)[0]
        if len(rows):
            x = G.astype(np.float32); x[G < 0] = np.nan
            p = np.nanmean(x, axis=1) / 2; maf = np.minimum(p, 1 - p); del x
            idx = causal_rows(z, rows, pos, maf)
            Gc = standardize(G[idx])
            r = (Gc @ Gp.T / n).astype(np.float64)
            r2a = r * r - (1 - r * r) / (n - 2)                    # bias-adjusted r~2, causal x pool
            pp = pos[pool]
            for t, rw in enumerate(rows):
                d = np.abs(pp - poss[rw]); pi = poss[rw]
                for b, (lo, hi) in enumerate(BANDS):
                    inb = (d > lo) & (d <= hi)
                    # exact count in the band (both sides) and covered length
                    def cnt(l1, l2):   # variants with position in (l1, l2]
                        return np.searchsorted(pos, l2, "right") - np.searchsorted(pos, l1, "right")
                    right = cnt(pi + lo, pi + hi) if np.isfinite(hi) else len(pos) - np.searchsorted(pos, pi + lo, "right")
                    left = (np.searchsorted(pos, pi - lo, "left") - np.searchsorted(pos, pi - hi, "left")) if np.isfinite(hi) \
                        else np.searchsorted(pos, pi - lo, "left")
                    out["M"][rw, b] = right + left
                    hr = min(pi + hi, pos[-1]); hl = max(pi - hi, pos[0])
                    out["len_kb"][rw, b] = (max(hr - (pi + lo), 0) + max((pi - lo) - hl, 0)) / 1000
                    for suf, sel in [("", inb), ("_small", inb & small)]:
                        v = r2a[t, sel]
                        out["k" + suf][rw, b] = len(v)
                        if len(v):
                            out["mean" + suf][rw, b] = v.mean()
                            out["se" + suf][rw, b] = v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan
        print(f"chr{c}: {len(rows):,} causal variants, {len(pos):,} variants, pool {len(pool):,} in {time.time() - t0:.0f}s", flush=True)
    # between-chromosome control: random pairs of pool variants on different chromosomes
    cs = sorted(inter_G)
    ca = rng.choice(cs, a.inter_pairs); cb = rng.choice(cs, a.inter_pairs)
    keep = ca != cb; ca, cb = ca[keep], cb[keep]
    ia = np.array([rng.integers(len(inter_G[c])) for c in ca]); ib = np.array([rng.integers(len(inter_G[c])) for c in cb])
    rr = np.array([inter_G[x][i] @ inter_G[y][j] / n for x, i, y, j in zip(ca, ia, cb, ib)], dtype=np.float64)
    inter = rr * rr - (1 - rr * rr) / (n - 2)
    # exact bias-adjusted 0.25-2 Mb band from the windowed scores (validation)
    xk = list(w["xkb"]); S, M = w["S"], w["M"].astype(float)
    sb = S[:, xk.index(2000)] - S[:, xk.index(250)]; mb = M[:, xk.index(2000)] - M[:, xk.index(250)]
    exact_val = sb * (n - 1) / (n - 2) - mb / (n - 2)
    np.savez_compressed(a.out, chr=chrs, pos=poss, maf=mafs, cls=z["cls"], end_dist=w["end_dist"], n=n,
                        bands=np.array(BNAME), band_lo=np.array([b[0] for b in BANDS]), band_hi=np.array([b[1] for b in BANDS]),
                        exact_val_0p25_2Mb=exact_val, exact_val_m=mb, inter_r2adj=inter,
                        m_chr=np.array([m_chr[c] for c in cs]), len_chr_kb=np.array([len_chr[c] for c in cs]), chroms=np.array(cs),
                        l_adj_2Mb=1 + S[:, xk.index(2000)] * (n - 1) / (n - 2) - (M[:, xk.index(2000)] - 1) / (n - 2),
                        m_2Mb=M[:, xk.index(2000)], m_1Mb=M[:, xk.index(1000)], **out)
    print(f"between-chromosome mean r~2 = {inter.mean():.3g} (SE {inter.std(ddof=1) / np.sqrt(len(inter)):.2g}, {len(inter):,} pairs)")


if __name__ == "__main__":
    main()
