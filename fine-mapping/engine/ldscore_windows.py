#!/usr/bin/env python3
"""Windowed LD sums for the causal variants of a finemap_sim.py run (same variants, candidates and in-sample r2).
For each causal variant i and window X: S(X) = sum of r2_ij over candidates j != i with |pos_j - pos_i| <= X,
and m(X) = number of candidates within +-X (including i). Windows up to +-2 Mb (a long-range check beyond the
+-1 Mb fine-mapping candidate window; end_dist = distance to the nearer chromosome end, as +-2 Mb windows are truncated
for causal variants within 2 Mb of an end).
Usage: ldscore_windows.py --npz run.npz --bed-pattern 'dir/grp_chr{c}' --chroms 1-18 --out ldw.npz [--complete-only] [--procs 24]
"""
import argparse
import multiprocessing as mp
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import sys
import time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from finemap_sim import read_bed, standardize  # noqa: E402

XKB = np.array([5, 10, 25, 50, 100, 200, 250, 500, 1000, 2000])
G_CHR = None; POS_CHR = None


def work(idxs):
    n = G_CHR.shape[1]
    S = np.zeros((len(idxs), len(XKB))); M = np.zeros((len(idxs), len(XKB)), np.int32)
    for t, i in enumerate(idxs):
        lo = np.searchsorted(POS_CHR, POS_CHR[i] - 2000000, "left")
        hi = np.searchsorted(POS_CHR, POS_CHR[i] + 2000000, "right")
        d = np.abs(POS_CHR[lo:hi] - POS_CHR[i])
        r = (G_CHR[lo:hi] @ G_CHR[i] / n).astype(np.float64)     # G_CHR is standardized once per chromosome
        r2 = np.minimum(r * r, 1.0); r2[i - lo] = 0.0
        for k, x in enumerate(XKB * 1000):
            inside = d <= x
            S[t, k] = r2[inside].sum(); M[t, k] = inside.sum()
    return S, M



def match_causal(pos, maf, cpos, cmaf):
    """bed row of each causal variant: same position, closest MAF; variants tied on position and MAF (e.g. split
    multi-allelic indels) are assigned distinct rows in file order, as finemap_sim.py stores causal variants in
    file order within a chromosome"""
    used, out = set(), []
    for p, m in zip(cpos, cmaf):
        cand = [c for c in np.nonzero(pos == p)[0] if c not in used]
        best = min(cand, key=lambda c: (round(abs(maf[c] - m), 6), c))
        used.add(best); out.append(best)
    out = np.array(out, np.int64)
    assert np.all(np.diff(out) > 0), "causal variants not in file order after matching"
    return out


def causal_rows(z, rows, pos, maf):
    """bed rows of the causal variants rows (one chromosome): the stored bed index when the run saved one (recent
    runs, engine/simulate_idealized.py; position checked), otherwise match_causal"""
    if "idx" in z.files:
        idx = z["idx"][rows].astype(np.int64)
        assert (pos[idx] == z["pos"][rows]).all() and np.all(np.diff(idx) > 0), "stored causal bed index inconsistent"
        return idx
    return match_causal(pos, maf, z["pos"][rows], z["maf"][rows])


def main():
    global G_CHR, POS_CHR
    ap = argparse.ArgumentParser()
    ap.add_argument("--npz", required=True); ap.add_argument("--bed-pattern", required=True)
    ap.add_argument("--chroms", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--complete-only", action="store_true"); ap.add_argument("--procs", type=int, default=24)
    a = ap.parse_args()
    z = np.load(a.npz)
    assert int(z["window"]) == 1000000
    chrs, poss, mafs = z["chr"], z["pos"], z["maf"]
    S = np.full((len(chrs), len(XKB)), np.nan); M = np.zeros((len(chrs), len(XKB)), np.int32)
    end_dist = np.zeros(len(chrs), np.int64)
    lo_c, hi_c = (int(v) for v in a.chroms.split("-"))
    for c in range(lo_c, hi_c + 1):
        rows = np.nonzero(chrs == c)[0]
        if len(rows) == 0:
            continue
        t0 = time.time()
        G_CHR, POS_CHR = read_bed(a.bed_pattern.format(c=c), a.complete_only)
        x = G_CHR.astype(np.float32); x[G_CHR < 0] = np.nan
        p = np.nanmean(x, axis=1) / 2; maf = np.minimum(p, 1 - p); del x
        idx = causal_rows(z, rows, POS_CHR, maf)
        assert np.allclose(maf[idx], mafs[rows], atol=1e-5)
        G_CHR = np.concatenate([standardize(G_CHR[k:k + 200000]) for k in range(0, len(G_CHR), 200000)])
        end_dist[rows] = np.minimum(POS_CHR[idx] - POS_CHR[0], POS_CHR[-1] - POS_CHR[idx])
        chunks = np.array_split(np.arange(len(rows)), max(1, min(len(rows), a.procs * 8)))
        with mp.get_context("fork").Pool(min(a.procs, len(chunks))) as pool:
            for ch, (s_, m_) in zip(chunks, pool.imap(work, [idx[ch] for ch in chunks])):
                S[rows[ch]] = s_; M[rows[ch]] = m_
        print(f"chr{c}: {len(rows):,} causal variants in {time.time() - t0:.0f}s", flush=True)
    assert (M[:, list(XKB).index(1000)] == z["ncand"]).all(), "candidate counts differ from the simulation"
    np.savez_compressed(a.out, chr=chrs, pos=poss, maf=mafs, cls=z["cls"], xkb=XKB, S=S, M=M, end_dist=end_dist)


if __name__ == "__main__":
    main()
