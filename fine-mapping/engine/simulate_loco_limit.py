#!/usr/bin/env python3
"""Localization by naive LOCO fine-mapping in the large-N limit, against a sparse polygenic
background on the focal chromosome.

Background architecture (one per replicate, shared by all causal variants): M_bg background variants genome-wide,
positions uniform per bp (allocated to chromosomes by length, multinomial; each position mapped to the nearest
MAF >= 1% variant), effects alpha_s ~ N(0, 1) (the scale cancels).
For causal variant i, with candidates C = all variants within +-1 Mb (as in finemap_sim.py), the background seen by
candidate l is u_l = sum_s r_ls alpha_s over background variants within +-D of i (D = 10 Mb livestock, 1 Mb human;
beyond D, chance correlations in the reference panel outweigh genuine LD). With standardized genotypes,
u_C = G_C (sum_s g_s alpha_s) / n (prefix sums over position-sorted background variants; R is never formed).
Large-N limit: LOCO z_l is proportional to b_l = beta * r_li + u_l, so the single-effect posterior concentrates on
argmax_l |b_l|; exact ties (identical proxies) share the mass equally, as the posterior does in finemap_sim.py.
Effect scale: beta^2 = kappa * v_i, with v_i the background variance at the causal variant (mean of u_i^2 over replicates).
P_X(kappa) = expected share of the posterior mass within +-X of i, for X in XS and kappa on a grid (1e-1 .. 1e4, 8 per decade).
Saved with the finemap_sim.py keys (P, cls, class_share, xs, ncand) and the kappa grid as "kappas", so that
engine/summarize_loco.py gives kappa*(X) directly.
Usage: simulate_loco_limit.py --sim-npz run.npz --bed-pattern 'dir/grp_chr{c}' --chroms 1-18 --out out.npz
                      --d-bg 10000000 [--m-bg 10000] [--reps 200] [--procs 60] [--seed 1]
"""
import argparse
import multiprocessing as mp
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import sys
import time
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from finemap_sim import read_bed, standardize, XS  # noqa: E402
from ldscore_windows import causal_rows  # noqa: E402

KAPPAS = 10 ** np.arange(-1, 4.00001, 1 / 8)
WINDOW = 1000000
G_CHR = POS_CHR = BG_POS = BG_PRE = None
D_BG = None


def work(idxs):
    n = G_CHR.shape[1]
    reps = len(BG_POS)
    out = np.zeros((len(idxs), len(KAPPAS), len(XS)), np.float32)
    ncand = np.zeros(len(idxs), np.int32); vbg = np.zeros(len(idxs))
    for t, i in enumerate(idxs):
        p = POS_CHR[i]
        lo = np.searchsorted(POS_CHR, p - WINDOW, "left"); hi = np.searchsorted(POS_CHR, p + WINDOW, "right")
        d = np.abs(POS_CHR[lo:hi] - p)
        order = np.argsort(d, kind="stable")
        ci = int(np.where(order == i - lo)[0][0]); order[[0, ci]] = order[[ci, 0]]
        d = d[order]
        Gw = standardize(G_CHR[lo:hi][order])
        r = Gw @ Gw[0] / n
        cut = [1] + [int(np.searchsorted(d, x, "right")) for x in XS[1:]]
        # background genotype-space vectors w_r = sum_{s within +-D of i} g_s alpha_s, from prefix sums
        W = np.empty((n, reps), np.float32)
        for rr in range(reps):
            a = np.searchsorted(BG_POS[rr], p - D_BG, "left"); b = np.searchsorted(BG_POS[rr], p + D_BG, "right")
            W[:, rr] = BG_PRE[rr][b] - BG_PRE[rr][a]
        U = Gw @ W / np.float32(n)                         # m x reps, background at every candidate
        v = float(np.mean(U[0].astype(np.float64) ** 2))
        vbg[t] = v; ncand[t] = hi - lo
        if v <= 0:
            out[t] = np.nan; continue
        for ki, kappa in enumerate(KAPPAS):
            B = np.abs(np.float32(np.sqrt(kappa * v)) * r[:, None] + U)
            mx = B.max(axis=0)
            tie = B >= mx * np.float32(1 - 1e-6)            # exact ties among identical proxies
            ntie = tie.sum(axis=0)
            cs = np.cumsum(tie[:cut[-1]], axis=0)              # prefix counts only up to the largest window
            for xi, c in enumerate(cut):
                out[t, ki, xi] = (cs[c - 1] / ntie).mean()
            if out[t, ki, 0] >= 0.9999:
                out[t, ki + 1:, :] = 1.0
                break
    return idxs, out, ncand, vbg


def main():
    global G_CHR, POS_CHR, BG_POS, BG_PRE, D_BG
    ap = argparse.ArgumentParser()
    ap.add_argument("--sim-npz", required=True); ap.add_argument("--bed-pattern", required=True)
    ap.add_argument("--chroms", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--d-bg", type=float, required=True); ap.add_argument("--m-bg", type=int, default=10000)
    ap.add_argument("--reps", type=int, default=200); ap.add_argument("--procs", type=int, default=60)
    ap.add_argument("--seed", type=int, default=1); ap.add_argument("--only-chr", type=int, default=None)
    ap.add_argument("--max-causal", type=int, default=None, help="testing: first N causal variants per chromosome")
    a = ap.parse_args()
    D_BG = a.d_bg
    z = np.load(a.sim_npz)
    chrs, poss, mafs = z["chr"], z["pos"], z["maf"]
    lo_c, hi_c = (int(v) for v in a.chroms.split("-"))
    chroms = list(range(lo_c, hi_c + 1))
    # chromosome spans (bp) for uniform-per-bp placement of the genome-wide background
    span = {}
    for c in chroms:
        pos = pd.read_csv(a.bed_pattern.format(c=c) + ".bim", sep=r"\s+", header=None, usecols=[3]).iloc[:, 0].to_numpy()
        span[c] = (pos[0], pos[-1])
    lens = np.array([span[c][1] - span[c][0] for c in chroms], float)
    rng = np.random.default_rng(a.seed)
    alloc = rng.multinomial(a.m_bg, lens / lens.sum(), size=a.reps)          # reps x chromosomes
    seeds = rng.integers(1 << 31, size=len(chroms))
    P = np.full((len(chrs), len(KAPPAS), len(XS)), np.nan, np.float32)
    ncand = np.zeros(len(chrs), np.int32); vbg = np.full(len(chrs), np.nan)
    for ci_, c in enumerate(chroms):
        rows = np.nonzero(chrs == c)[0]
        if a.only_chr is not None and c != a.only_chr:
            continue
        if a.max_causal is not None:
            rows = rows[:a.max_causal]
        if len(rows) == 0:
            continue
        t0 = time.time()
        G_CHR, POS_CHR = read_bed(a.bed_pattern.format(c=c))
        n = G_CHR.shape[1]
        x = G_CHR.astype(np.float32); x[G_CHR < 0] = np.nan
        p_ = np.nanmean(x, axis=1) / 2; maf = np.minimum(p_, 1 - p_); del x
        idx = causal_rows(z, rows, POS_CHR, maf)
        # background architecture on this chromosome, one per replicate: positions, effects, genotype prefix sums
        crng = np.random.default_rng(seeds[ci_])
        BG_POS, BG_PRE = [], []
        for rr in range(a.reps):
            k = alloc[rr, ci_]
            bp = crng.uniform(span[c][0], span[c][1], k)
            j = np.clip(np.searchsorted(POS_CHR, bp), 1, len(POS_CHR) - 1)
            j = np.where(np.abs(POS_CHR[j - 1] - bp) <= np.abs(POS_CHR[j] - bp), j - 1, j)    # nearest variant
            j = np.sort(j)
            alpha = crng.standard_normal(len(j))
            gs = standardize(G_CHR[j]).astype(np.float64) * alpha[:, None]
            pre = np.zeros((len(j) + 1, n)); np.cumsum(gs, axis=0, out=pre[1:])
            BG_POS.append(POS_CHR[j]); BG_PRE.append(pre)
        chunks = np.array_split(idx, max(1, min(len(idx), a.procs * 4)))
        with mp.get_context("fork").Pool(min(a.procs, len(chunks))) as pool:
            for ch, out, nc_, v_ in pool.imap(work, chunks):
                sel = rows[np.searchsorted(idx, ch)]
                P[sel] = out; ncand[sel] = nc_; vbg[sel] = v_
        print(f"chr{c}: {len(rows):,} causal variants, background {alloc[:, ci_].mean():.0f} per replicate, "
              f"{time.time() - t0:.0f}s", flush=True)
    keep = ~np.isnan(P[:, 0, 0])
    np.savez_compressed(a.out, P=P[keep], src_row=np.nonzero(keep)[0], cls=z["cls"][keep], chr=chrs[keep], pos=poss[keep], maf=mafs[keep],
                        class_share=z["class_share"], xs=XS, kappas=KAPPAS, ncand=ncand[keep], v_bg=vbg[keep],
                        m_bg=a.m_bg, d_bg=a.d_bg, reps=a.reps, window=WINDOW)


if __name__ == "__main__":
    main()
