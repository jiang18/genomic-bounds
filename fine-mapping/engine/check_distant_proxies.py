#!/usr/bin/env python3
"""Strong proxies 1-2 Mb away from the causal variants (Section S18.3).
For each causal variant of an idealized run that is at least 2 Mb from both chromosome ends (first/last variant-set
position), max r2 (in-sample, unrelated sample) with any variant-set member at distance d, 1 Mb < d <= 2 Mb (both
sides). Shares with max r2 >= 0.9, 0.99, 0.999 for all MAF (combined with the MAF-class weights) and each class.
Usage: check_distant_proxies.py --npz idealized/POP.npz --bed-pattern 'variant_sets/POP_chr{c}' --chroms 1-18 --population NAME
                        --out candidate_region/POP_metric.npz [--procs 100]
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import argparse
import multiprocessing as mp
import sys
import time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from finemap_sim import read_bed, standardize  # noqa: E402

G_CHR = POS_CHR = None
THR = [0.9, 0.99, 0.999]


def work(idxs):
    n = G_CHR.shape[1]
    out = np.zeros(len(idxs))
    for t, i in enumerate(idxs):
        p = POS_CHR[i]
        lo = np.searchsorted(POS_CHR, p - 2_000_000, "left"); hi = np.searchsorted(POS_CHR, p + 2_000_000, "right")
        d = np.abs(POS_CHR[lo:hi] - p)
        sel = np.nonzero((d > 1_000_000) & (d <= 2_000_000))[0] + lo
        r = (G_CHR[sel] @ G_CHR[i]).astype(np.float64) / n
        out[t] = min(float(np.max(r * r)), 1.0) if len(sel) else np.nan
    return out


def main():
    global G_CHR, POS_CHR
    ap = argparse.ArgumentParser()
    ap.add_argument("--npz", required=True); ap.add_argument("--bed-pattern", required=True)
    ap.add_argument("--chroms", required=True); ap.add_argument("--population", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--procs", type=int, default=100)
    a = ap.parse_args()
    z = np.load(a.npz)
    chrs, poss, idxs, cls, w = z["chr"], z["pos"], z["idx"], z["cls"], z["class_share"]
    maxr2 = np.full(len(chrs), np.nan)
    eligible = np.zeros(len(chrs), bool)
    lo_c, hi_c = (int(v) for v in a.chroms.split("-"))
    for c in range(lo_c, hi_c + 1):
        rows = np.nonzero(chrs == c)[0]
        if len(rows) == 0:
            continue
        t0 = time.time()
        g, POS_CHR = read_bed(a.bed_pattern.format(c=c))
        assert (g >= 0).all()
        idx = idxs[rows]
        assert (POS_CHR[idx] == poss[rows]).all()
        ok = (POS_CHR[idx] - POS_CHR[0] >= 2_000_000) & (POS_CHR[-1] - POS_CHR[idx] >= 2_000_000)
        eligible[rows] = ok
        rows, idx = rows[ok], idx[ok]
        G_CHR = np.concatenate([standardize(g[k:k + 200000]) for k in range(0, len(g), 200000)]); del g
        chunks = np.array_split(np.arange(len(rows)), max(1, min(len(rows), a.procs * 8)))
        with mp.get_context("fork").Pool(min(a.procs, len(chunks))) as pool:
            for ch, r_ in zip(chunks, pool.imap(work, [idx[ch] for ch in chunks])):
                maxr2[rows[ch]] = r_
        print(f"chr{c}: {len(rows):,} eligible causal variants, {time.time() - t0:.0f}s", flush=True)
    e = eligible & np.isfinite(maxr2)
    summ = {}
    for t in THR:
        b = maxr2[e] >= t; ce = cls[e]
        pc = [b[ce == k].mean() for k in range(4)]
        summ[t] = [float(np.dot(w, pc))] + pc
    np.savez_compressed(a.out, chr=chrs, pos=poss, idx=idxs, cls=cls, eligible=eligible, maxr2_1to2mb=maxr2, class_share=w,
                        thr=np.array(THR), share=np.array([summ[t] for t in THR]), population=a.population)
    print(f"{a.population}: {e.sum():,} causal variants >= 2 Mb from an end; share max r2 >= 0.9/0.99/0.999 (all MAF): "
          + " / ".join(f"{summ[t][0]:.3f}" for t in THR) + "; common: " + " / ".join(f"{summ[t][4]:.3f}" for t in THR))


if __name__ == "__main__":
    main()
