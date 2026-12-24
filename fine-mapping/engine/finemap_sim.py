#!/usr/bin/env python3
"""Expected fine-mapping posterior mass near the causal variant under the single-effect model, by simulation.

For a causal variant i with lambda = N * beta^2 (the NCP eta in the paper; standardized genotypes and phenotype, large N),
the marginal z-scores of all candidates j within +-W of i are
    z = sqrt(lambda) * R[:, i] + eps,   eps ~ N(0, R),
with R the LD (correlation) matrix of the reference sample. Using the standardized genotype matrix G (m x n,
rows = variants) and R = G G^T / n:  R[:, i] = G g_i / n and eps = G u / sqrt(n), u ~ N(0, I_n) (exact).
PIP_j = exp(z_j^2 / 2) / sum_k exp(z_k^2 / 2)   (profile likelihood; E[(z_i^2 - z_j^2)/2] = lambda (1 - r_ij^2)/2, Eq. 14)
P_X   = sum of PIP_j over candidates with |pos_j - pos_i| <= X     (X = 0: the causal variant itself)
The same noise draws are reused across the lambda grid (common random numbers). Expected P_X is the mean over replicates.

Causal variants: stratified by MAF class (equal numbers per class), excluding variants within W of a chromosome end.
Candidates: every variant in the (MAF >= 1%) bed files. With --complete-only, variants with any missing genotype are
dropped (mean imputation would attenuate r by about (1 - missing rate)); otherwise missing genotypes are mean-imputed.
Also recorded per causal variant: number of candidates with r2 >= 0.8, 0.9, 0.95, 0.999 at distance >= 5, 25, 50 kb.

Usage: finemap_sim.py --bed-pattern 'dir/grp_chr{c}' --chroms 1-18 --out out.npz [--n-causal 50000] [--window 1000000]
                      [--reps 200] [--procs 100] [--seed 1]
"""
import argparse
import multiprocessing as mp
import os
import time
import numpy as np
import pandas as pd

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

MAFB = np.array([0.01, 0.05, 0.10, 0.20, 0.5000001])
XS = np.array([0, 5000, 10000, 25000, 50000, 100000])
LAMS = 10 ** np.arange(0, 5.0001, 1 / 8)          # 1 .. 1e5, 8 per decade
KX = np.array([5000, 25000, 50000, 100000]); KT = np.array([0.8, 0.9, 0.95, 0.999])


def read_bed(prefix, complete_only=False):
    """Return allele counts (m x n, int8, -1 = missing) and bp positions (optionally complete variants only)."""
    pos = pd.read_csv(prefix + ".bim", sep=r"\s+", header=None, usecols=[3]).iloc[:, 0].to_numpy()
    n = sum(1 for _ in open(prefix + ".fam"))
    m, bpv = len(pos), (n + 3) // 4
    raw = np.fromfile(prefix + ".bed", dtype=np.uint8, offset=3).reshape(m, bpv)
    g = np.empty((m, bpv * 4), np.int8)
    lut = np.array([2, -1, 1, 0], np.int8)       # 00 hom A1, 01 missing, 10 het, 11 hom A2  -> A1 count
    for k in range(4):
        g[:, k::4] = lut[(raw >> (2 * k)) & 3]
    g = g[:, :n]
    if complete_only:
        keep = (g >= 0).all(axis=1)
        g, pos = g[keep], pos[keep]
    return g, pos


def standardize(g):
    x = g.astype(np.float32)
    miss = g < 0
    x[miss] = np.nan
    mu = np.nanmean(x, axis=1, keepdims=True)
    x = np.where(miss, mu, x) - mu
    sd = np.sqrt((x ** 2).mean(axis=1, keepdims=True))
    return x / np.maximum(sd, 1e-8)


G_CHR = None; POS_CHR = None; ARGS = None


def work(task):
    idxs, seed = task
    rng = np.random.default_rng(seed)
    n = G_CHR.shape[1]
    out_p = np.zeros((len(idxs), len(LAMS), len(XS)), np.float32)
    out_k = np.zeros((len(idxs), len(KX), len(KT)), np.int32)
    ncand = np.zeros(len(idxs), np.int32)
    for t, i in enumerate(idxs):
        lo = np.searchsorted(POS_CHR, POS_CHR[i] - ARGS.window, "left")
        hi = np.searchsorted(POS_CHR, POS_CHR[i] + ARGS.window, "right")
        d = np.abs(POS_CHR[lo:hi] - POS_CHR[i])
        order = np.argsort(d, kind="stable")                # causal first (d = 0), then by distance
        ci = int(np.where(order == i - lo)[0][0])
        order[[0, ci]] = order[[ci, 0]]                     # make sure the causal variant is row 0
        d = d[order]
        Gw = standardize(G_CHR[lo:hi][order])               # m x n, rows sorted by distance
        r = Gw @ Gw[0] / n
        r2 = r * r
        cut = [1] + [int(np.searchsorted(d, x, "right")) for x in XS[1:]]   # windows are prefixes
        # row segments [0,1), [1,c1), ..., [c_last, m); np.add.reduceat returns row b (not 0) for an empty segment
        # [b, b), so empty segments are zeroed explicitly; trailing bounds at m (empty segments) are not passed
        m_ = len(d)
        bounds = np.array([0] + cut, dtype=np.intp)
        empty = bounds >= np.append(bounds[1:], m_)
        valid = bounds < m_
        eps = Gw @ rng.standard_normal((n, ARGS.reps)).astype(np.float32) / np.float32(np.sqrt(n))
        z = np.empty_like(eps)
        for li, lam in enumerate(LAMS):
            np.multiply(r[:, None], np.float32(np.sqrt(lam)), out=z)
            z += eps
            np.multiply(z, z, out=z); z *= np.float32(0.5)
            z -= z.max(axis=0, keepdims=True)
            np.exp(z, out=z)
            seg = np.zeros((len(bounds), z.shape[1]))
            seg[valid] = np.add.reduceat(z, bounds[valid], axis=0)
            seg[empty] = 0.0
            cs = np.cumsum(seg, axis=0)
            tot = cs[-1]
            for xi in range(len(cut)):
                out_p[t, li, xi] = (cs[xi] / tot).mean()
            if out_p[t, li, 0] >= 0.9999:                  # saturated: all larger lambda give P_X = 1
                out_p[t, li + 1:, :] = 1.0
                break
        for a_, x in enumerate(KX):
            far = d >= x
            for b, thr in enumerate(KT):
                out_k[t, a_, b] = int(np.sum(far & (r2 >= thr)))
        ncand[t] = hi - lo
    return idxs, out_p, out_k, ncand


def main():
    global G_CHR, POS_CHR, ARGS
    ap = argparse.ArgumentParser()
    ap.add_argument("--bed-pattern", required=True)
    ap.add_argument("--chroms", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-causal", type=int, default=50000)
    ap.add_argument("--window", type=int, default=1000000)
    ap.add_argument("--reps", type=int, default=200)
    ap.add_argument("--procs", type=int, default=100)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--complete-only", action="store_true")
    ap.add_argument("--lam-per-decade", type=int, default=8, help="lambda grid density (default 8 per decade)")
    ap.add_argument("--only-chr", default=None, help="restrict causal variants to one chromosome (testing)")
    ap.add_argument("--causal-pos", type=int, default=None, help="single causal variant at this bp (testing)")
    ARGS = a = ap.parse_args()
    global LAMS
    LAMS = 10 ** np.arange(0, 5.0001, 1 / a.lam_per_decade)
    lo_c, hi_c = (int(v) for v in a.chroms.split("-"))
    chroms = list(range(lo_c, hi_c + 1))
    rng = np.random.default_rng(a.seed)
    # pass 1: MAF and eligibility of every variant
    info = []
    for c in chroms:
        g, pos = read_bed(a.bed_pattern.format(c=c), a.complete_only)
        x = g.astype(np.float32); x[g < 0] = np.nan
        p = np.nanmean(x, axis=1) / 2; maf = np.minimum(p, 1 - p)
        ok = (pos - pos[0] >= a.window) & (pos[-1] - pos >= a.window)
        if a.only_chr is not None and str(c) != a.only_chr:
            ok[:] = False
        info.append(pd.DataFrame({"chr": c, "idx": np.arange(len(pos)), "pos": pos, "maf": maf, "ok": ok}))
    info = pd.concat(info, ignore_index=True)
    info["cls"] = np.searchsorted(MAFB, info["maf"], side="right") - 1
    elig = info[info["ok"] & (info["cls"] >= 0) & (info["cls"] <= 3)]
    class_share = elig.groupby("cls").size() / len(elig)       # genome-wide share of each MAF class (weights)
    if a.causal_pos is not None:
        sel = elig[elig["pos"] == a.causal_pos].head(1)
    else:
        per = a.n_causal // 4
        sel = pd.concat([s.sample(n=min(per, len(s)), random_state=int(rng.integers(1 << 31))) for _, s in elig.groupby("cls")])
    sel = sel.sort_values(["chr", "idx"])
    print(f"eligible causal variants: {len(elig):,}; selected {len(sel):,}; class shares {class_share.round(3).to_dict()}", flush=True)
    res_p, res_k, res_n, res_meta = [], [], [], []
    for c in chroms:
        s = sel[sel["chr"] == c]
        if s.empty:
            continue
        t0 = time.time()
        G_CHR, POS_CHR = read_bed(a.bed_pattern.format(c=c), a.complete_only)
        idxs = s["idx"].to_numpy()
        chunks = np.array_split(idxs, max(1, min(len(idxs), a.procs * 4)))
        tasks = [(ch, int(rng.integers(1 << 31))) for ch in chunks if len(ch)]
        with mp.get_context("fork").Pool(min(a.procs, len(tasks))) as pool:
            for ch, p_, k_, n_ in pool.imap(work, tasks):
                res_p.append(p_); res_k.append(k_); res_n.append(n_)
                res_meta.append(s.set_index("idx").loc[ch, ["chr", "pos", "maf", "cls"]].reset_index())
        print(f"chr{c}: {len(idxs):,} causal variants in {time.time() - t0:.0f}s", flush=True)
    meta = pd.concat(res_meta, ignore_index=True)
    np.savez_compressed(a.out, P=np.concatenate(res_p), K=np.concatenate(res_k), ncand=np.concatenate(res_n),
                        chr=meta["chr"].to_numpy(), pos=meta["pos"].to_numpy(), maf=meta["maf"].to_numpy(),
                        cls=meta["cls"].to_numpy(), lams=LAMS, xs=XS, kx=KX, kt=KT,
                        class_share=class_share.reindex(range(4)).to_numpy(), reps=a.reps, window=a.window)


if __name__ == "__main__":
    main()
