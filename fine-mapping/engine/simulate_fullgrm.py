#!/usr/bin/env python3
"""Full-GRM fine-mapping simulation (Sections S12.2 and S17.2).

Statistics are drawn from N(sqrt(lambda_full) R_V[, i], R_V) on real sequence LD, with relatives kept.
  Z    genotypes standardized within the (unpruned) sample, N individuals
  G    = Z_g Z_g' / M_g from the GRM markers (mean diagonal 1);  G = U diag(gamma) U'
  V    = h2 G + (1 - h2) I;  K = Z_C' V^-1 Z_C;  R_V = D^-1/2 K D^-1/2;  R = Z_C' Z_C / N
Exact implementation: A = Z U (rows = variants) is computed once per chromosome; for each h2, row j of the GLS
"genotype" matrix is A_j * s / sqrt(K_jj / N) with s_k = (h2 gamma_k + 1 - h2)^-1/2, so that R_V = A~ A~' / N.
The idealized ordinary-LD run uses s = 1 (R exactly). The engine is finemap_sim.py's, unchanged: r = X X[0] / N,
eps = X u / sqrt(N), u ~ N(0, I_N), z = sqrt(lambda) r + eps, PIP ~ exp(z^2/2), P_X per window; the same u is used for
the idealized run and all h2 (common random numbers across settings and across lambda).
Pair quantities (Output 1, sanity checks) are computed in float64 from A for every causal-candidate pair.

The unpruned bed must equal the variant-set bim row for row (engine/check_fullgrm_genotypes.py), so causal
variants are located by the stored bed index (idx); every sampled causal variant is used.
Usage: simulate_fullgrm.py --sample DUR --bed-pattern 'results/fullgrm/bed/DUR_chr{c}' --chroms 1-18
                      --causal-npz results/idealized/DUR.npz --grm-prefix results/fullgrm/grm/DUR
                      --out-dir results/fullgrm/npz --seed S [--procs 100]
       simulate_fullgrm.py --validate-engine --bed-pattern ...   (bit-exact comparison of the copied engine loop with finemap_sim.work)
"""
import argparse
import multiprocessing as mp
import os
import sys
import time
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import finemap_sim  # noqa: E402
from finemap_sim import read_bed, XS  # noqa: E402

LAMS = 10 ** np.arange(0, 4.00001, 1 / 8)            # 1 .. 1e4, 8 per decade (33 values)
H2 = [0.1, 0.3, 0.5, 0.7, 0.9]
H2_CHECK = 1e-6
# columns of the weight matrix W: 0 = ideal (s = 1), 1 = h2 1e-6 (check), 2.. = H2
HCOL = [None, H2_CHECK] + H2
ENGINE_COLS = [0] + list(range(2, 2 + len(H2)))       # ideal + the five h2
ENGINE_LABELS = ["ideal"] + [f"h{h}" for h in H2]
R2_EDGES = np.array([0.5, 0.8, 0.9, 0.95, 0.99, 0.999])
R2_LABELS = ["[0.5,0.8)", "[0.8,0.9)", "[0.9,0.95)", "[0.95,0.99)", "[0.99,0.999)", ">=0.999"]
TOP_MIN = 1e-4                                        # top bin: only pairs with 1 - r2 > 1e-4
LR_LO, LR_STEP, LR_NB = -2.0, 0.002, 3000             # histogram of log10(rho): [-2, 4) in 0.002 steps (+ under/over)
WINDOW = 1_000_000
NT_BLAS = 64

A = POS = W = S32 = None
NSAMP = 0
REPS = 200


def posterior_mass(r, eps, d):
    """finemap_sim.work's lambda loop, copied unchanged (validated bit-exact with --validate-engine)."""
    cut = [1] + [int(np.searchsorted(d, x, "right")) for x in XS[1:]]
    m_ = len(d)
    bounds = np.array([0] + cut, dtype=np.intp)
    empty = bounds >= np.append(bounds[1:], m_)
    valid = bounds < m_
    out = np.zeros((len(LAMS), len(XS)), np.float32)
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
            out[li, xi] = (cs[xi] / tot).mean()
        if out[li, 0] >= 0.9999:
            out[li + 1:, :] = 1.0
            break
    return out


def window_order(i):
    p = POS[i]
    lo = np.searchsorted(POS, p - WINDOW, "left"); hi = np.searchsorted(POS, p + WINDOW, "right")
    d = np.abs(POS[lo:hi] - p)
    order = np.argsort(d, kind="stable")
    ci = int(np.where(order == i - lo)[0][0]); order[[0, ci]] = order[[ci, 0]]
    return lo, hi, order, d[order]


def work(task):
    idxs, seed, cls = task
    rng = np.random.default_rng(seed)
    N = NSAMP; nw = W.shape[1]; nh = len(H2)
    out_p = np.zeros((len(ENGINE_COLS), len(idxs), len(LAMS), len(XS)), np.float32)
    kii = np.zeros((len(idxs), nw)); ncand = np.zeros(len(idxs), np.int32)
    bound = np.full((len(idxs), nw - 1), -np.inf)       # max (LHS - RHS) / (N / (1 - h2)) over pairs; cols 1e-6, H2
    bound_rel = np.full((len(idxs), nw - 1), -np.inf)   # max (LHS - RHS) / RHS over pairs with 1 - r2 > 1e-6
    chk_r = np.zeros(len(idxs)); chk_rho = np.zeros(len(idxs))   # h2 = 1e-6: max |R_V - r|, max |rho - 1|
    npair = np.zeros(len(idxs), np.int32)
    hist = np.zeros((nh, 4, len(R2_EDGES), LR_NB + 2), np.int64)
    nlt1 = np.zeros((nh, 4, len(R2_EDGES)), np.int64)
    excl_top = np.zeros(4, np.int64)
    for t, i in enumerate(idxs):
        c = int(cls[t])
        lo, hi, order, d = window_order(i)
        m = hi - lo; i0 = i - lo; ncand[t] = m
        Aw = A[lo:hi]
        a0 = A[i]
        # ---- pair quantities in float64 (all candidates) ----
        K0 = Aw @ (W * a0[:, None])                      # m x nw: K_0j per setting
        Kjj = np.empty((m, nw))
        for b in range(0, m, 1024):
            blk = Aw[b:b + 1024]
            Kjj[b:b + 1024] = (blk * blk) @ W
        # zero-variance candidates (zero rows, as in finemap_sim.standardize): r = R_V = 0, eps = 0; any positive K_jj
        # keeps the normalized row at zero
        Kjj[Kjj[:, 0] == 0] = N
        K00 = K0[i0].copy()
        kii[t] = K00 / N
        Rv = K0 / np.sqrt(K00[None, :] * Kjj)              # m x nw correlations; column 0 = ordinary LD r
        r = Rv[:, 0]; r2 = r * r
        oth = np.ones(m, bool); oth[i0] = False
        omr = 1 - r2
        for s in range(1, nw):
            h2 = HCOL[s]
            lhs = K00[s] - K0[:, s] ** 2 / Kjj[:, s]
            rhs = N * omr / (1 - h2)
            bound[t, s - 1] = np.max(((lhs - rhs) / (N / (1 - h2)))[oth])
            ok = oth & (omr > 1e-6)
            if ok.any():
                bound_rel[t, s - 1] = np.max((lhs[ok] - rhs[ok]) / rhs[ok])
        chk_r[t] = np.max(np.abs(Rv[oth, 1] - r[oth])) if m > 1 else 0.0
        sel = oth & (r2 >= R2_EDGES[0])
        top_bad = sel & (r2 >= R2_EDGES[-1]) & (omr <= TOP_MIN)
        excl_top[c] += int(top_bad.sum())
        sel &= ~top_bad
        npair[t] = int(sel.sum())
        if sel.any():
            rb = np.searchsorted(R2_EDGES, r2[sel], "right") - 1
            den = omr[sel]
            rho_chk = (1 - Rv[sel, 1] ** 2) / den
            chk_rho[t] = np.max(np.abs(rho_chk - 1))
            for hi_, s in enumerate(range(2, nw)):
                rho = (1 - Rv[sel, s] ** 2) / den
                lr = np.log10(np.maximum(rho, 1e-300))
                bi = np.clip(np.floor((lr - LR_LO) / LR_STEP).astype(np.int64) + 1, 0, LR_NB + 1)
                np.add.at(hist[hi_, c], (rb, bi), 1)
                np.add.at(nlt1[hi_, c], rb[rho < 1], 1)
        # ---- engine (float32, as finemap_sim.py) on R (ideal) and R_V (each h2), same u ----
        A32 = np.empty((m, N), np.float32)
        for b in range(0, m, 2048):
            A32[b:b + 2048] = Aw[order[b:b + 2048]]
        Ko = Kjj[order]
        u = rng.standard_normal((N, REPS)).astype(np.float32)
        X = np.empty_like(A32)
        for e, col in enumerate(ENGINE_COLS):
            np.multiply(A32, S32[col][None, :], out=X)
            X *= (1.0 / np.sqrt(Ko[:, col] / N)).astype(np.float32)[:, None]
            rr = X @ X[0] / N
            eps = X @ u / np.float32(np.sqrt(N))
            out_p[e, t] = posterior_mass(rr, eps, d)
        del A32, X
    return idxs, out_p, kii, ncand, bound, bound_rel, chk_r, chk_rho, npair, hist, nlt1, excl_top


def standardize64(g):
    """float64 version of finemap_sim.standardize (same sd floor: a constant genotype row becomes a zero row)"""
    x = g.astype(np.float64)
    x -= x.mean(axis=1, keepdims=True)
    x /= np.maximum(np.sqrt((x * x).mean(axis=1, keepdims=True)), 1e-8)
    return x


def build_grm(prefix, chroms):
    gs = []
    for c in chroms:
        g, _ = read_bed(f"{prefix}_chr{c}")
        assert (g >= 0).all(), "missing genotypes in GRM markers"
        gs.append(g)
    g = np.concatenate(gs); del gs
    const = (g == g[:, :1]).all(axis=1)                   # e.g. all-heterozygous artefacts: zero variance
    g = g[~const]
    print(f"GRM markers with zero variance removed: {int(const.sum())}", flush=True)
    mg, n = g.shape
    with threadpool_limits(limits=NT_BLAS):
        Zg = standardize64(g)
        Gm = Zg.T @ Zg / mg
        del Zg
        gam, U = np.linalg.eigh(Gm)
    return mg, float(np.mean(np.diag(Gm))), gam, U, int(const.sum())


def validate_engine(a):
    """Compare posterior_mass with finemap_sim.work on the same genotypes and seed (expect identical P)."""
    g, pos = read_bed(a.bed_pattern.format(c=a.validate_chr))
    finemap_sim.G_CHR, finemap_sim.POS_CHR = g, pos
    finemap_sim.ARGS = argparse.Namespace(window=WINDOW, reps=REPS)
    finemap_sim.LAMS = 10 ** np.arange(0, 5.0001, 1 / 8)
    idxs = np.linspace(len(pos) * 0.2, len(pos) * 0.8, a.validate_n).astype(int)
    _, ref, _, _ = finemap_sim.work((idxs, 12345))
    rng = np.random.default_rng(12345); n = g.shape[1]
    global POS
    POS = pos
    mx = 0.0
    for t, i in enumerate(idxs):
        lo, hi, order, d = window_order(i)
        Gw = finemap_sim.standardize(g[lo:hi][order])
        rr = Gw @ Gw[0] / n
        eps = Gw @ rng.standard_normal((n, REPS)).astype(np.float32) / np.float32(np.sqrt(n))
        mine = posterior_mass(rr, eps, d)
        mx = max(mx, float(np.max(np.abs(mine - ref[t, :len(LAMS)]))))
    print(f"engine validation: {len(idxs)} causal variants, max |P_mine - P_finemap_sim| = {mx:.3g}", flush=True)


def main():
    global A, POS, W, S32, NSAMP
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample"); ap.add_argument("--bed-pattern", required=True); ap.add_argument("--chroms")
    ap.add_argument("--causal-npz"); ap.add_argument("--grm-prefix")
    ap.add_argument("--out-dir"); ap.add_argument("--procs", type=int, default=100); ap.add_argument("--seed", type=int)
    ap.add_argument("--only-chr", type=int, default=None); ap.add_argument("--max-causal", type=int, default=None)
    ap.add_argument("--validate-engine", action="store_true"); ap.add_argument("--validate-chr", type=int, default=18)
    ap.add_argument("--validate-n", type=int, default=40)
    a = ap.parse_args()
    if a.validate_engine:
        with threadpool_limits(limits=1):
            validate_engine(a)
        return
    lo_c, hi_c = (int(v) for v in a.chroms.split("-"))
    chroms = list(range(lo_c, hi_c + 1))
    t00 = time.time()
    mg, gdiag, gam, U, nconst = build_grm(a.grm_prefix, chroms)
    NSAMP = N = U.shape[0]
    W = np.empty((N, len(HCOL)))
    W[:, 0] = 1.0
    for s in range(1, len(HCOL)):
        W[:, s] = 1.0 / (HCOL[s] * gam + 1 - HCOL[s])
    S32 = np.sqrt(W.T).astype(np.float32)                 # nw x N
    print(f"{a.sample}: N = {N}, M_g = {mg}, mean diag(G) = {gdiag:.12f}, gamma min/max = {gam.min():.3g}/{gam.max():.3g}, "
          f"eigenvalues < 1e-8: {(gam < 1e-8).sum()}; GRM {time.time() - t00:.0f}s", flush=True)
    np.savez(f"{a.out_dir}/{a.sample}_grm.npz", gamma=gam, M_g=mg, mean_diag=gdiag, N=N, n_const_removed=nconst)
    z = np.load(a.causal_npz)
    zc, zp, zm, zcls, zidx = z["chr"], z["pos"], z["maf"], z["cls"], z["idx"]
    rng = np.random.default_rng(a.seed)
    nc_all = len(zc)
    nset = len(ENGINE_COLS); nw = len(HCOL); nh = len(H2)
    P = np.full((nset, nc_all, len(LAMS), len(XS)), np.nan, np.float32)
    KII = np.full((nc_all, nw), np.nan); NC = np.zeros(nc_all, np.int32); MAFU = np.full(nc_all, np.nan)
    BND = np.full((nc_all, nw - 1), np.nan); BNDR = np.full((nc_all, nw - 1), np.nan)
    CHKR = np.full(nc_all, np.nan); CHKRHO = np.full(nc_all, np.nan); NPAIR = np.zeros(nc_all, np.int32)
    HIST = np.zeros((nh, 4, len(R2_EDGES), LR_NB + 2), np.int64); NLT1 = np.zeros((nh, 4, len(R2_EDGES)), np.int64)
    EXCL = np.zeros(4, np.int64); dropped = []
    for c in chroms:
        rows = np.nonzero(zc == c)[0]
        if a.only_chr is not None and c != a.only_chr:
            continue
        if a.max_causal is not None:
            rows = rows[:a.max_causal]
        if len(rows) == 0:
            continue
        t0 = time.time()
        # causal variants: stored variant-set bed index (the unpruned bim equals the variant-set bim)
        iu = zidx[rows].astype(np.int64)
        assert np.all(np.diff(iu) > 0), "causal bed index not increasing"
        # unpruned genotypes -> A = Z U (float64)
        g, POS = read_bed(a.bed_pattern.format(c=c))
        assert (g >= 0).all(), "missing genotypes: never mean-impute"
        assert (POS[iu] == zp[rows]).all(), "causal positions differ from the variant set"
        m_chr = len(POS)
        A = np.empty((m_chr, N))
        mafu = np.empty(m_chr)
        zvar = np.zeros(m_chr, bool)
        with threadpool_limits(limits=NT_BLAS):
            for b in range(0, m_chr, 20000):
                gb = g[b:b + 20000]
                p_ = gb.mean(axis=1, dtype=np.float64) / 2; mafu[b:b + 20000] = np.minimum(p_, 1 - p_)
                zvar[b:b + 20000] = (gb == gb[:, :1]).all(axis=1)
                A[b:b + 20000] = standardize64(gb) @ U
        del g
        # a causal variant with zero variance in the sample (all heterozygous) carries no signal: dropped
        zc_ = zvar[iu]
        for r_, j in zip(rows[zc_], iu[zc_]):
            dropped.append((c, int(POS[j]), "", "", int(zcls[r_]), "zero_variance"))
        rows, iu = rows[~zc_], iu[~zc_]
        MAFU[rows] = mafu[iu]
        t1 = time.time()
        nch = max(1, min(len(iu), a.procs * 3))
        parts = np.array_split(np.arange(len(iu)), nch)
        tasks = [(iu[p], int(rng.integers(1 << 31)), zcls[rows[p]]) for p in parts if len(p)]
        with threadpool_limits(limits=1):
            with mp.get_context("fork").Pool(min(a.procs, len(tasks))) as pool:
                for ch, op, kii, ncd, bd, bdr, ck, ckr, npr, hst, nl, ex in pool.imap(work, tasks):
                    sel = rows[np.searchsorted(iu, ch)]
                    P[:, sel] = op; KII[sel] = kii; NC[sel] = ncd; BND[sel] = bd; BNDR[sel] = bdr
                    CHKR[sel] = ck; CHKRHO[sel] = ckr; NPAIR[sel] = npr
                    HIST += hst; NLT1 += nl; EXCL += ex
        A = None
        print(f"chr{c}: {len(iu):,} causal variants ({(zc == c).sum() - len(iu)} dropped), {m_chr:,} candidates "
              f"({int(zvar.sum())} with zero variance); "
              f"rotation {t1 - t0:.0f}s, simulation {time.time() - t1:.0f}s", flush=True)
    keep = ~np.isnan(P[0, :, 0, 0])
    base = dict(cls=zcls[keep], chr=zc[keep], pos=zp[keep], idx=zidx[keep], id=z["id"][keep], maf=MAFU[keep], maf_main=zm[keep],
                class_share=z["class_share"],
                xs=XS, lams=LAMS, ncand=NC[keep], reps=REPS, window=WINDOW)
    for e, lab in enumerate(ENGINE_LABELS):
        np.savez_compressed(f"{a.out_dir}/{a.sample}_{lab}.npz", P=P[e, keep], setting=lab,
                            h2=(np.nan if lab == "ideal" else float(lab[1:])), **base)
    dr = pd.DataFrame(dropped, columns=["chr", "pos", "a1", "a2", "cls", "reason"])
    np.savez_compressed(f"{a.out_dir}/{a.sample}_pairs.npz", hcol=np.array([np.nan] + HCOL[1:]), h2=np.array(H2),
                        kii_over_N=KII[keep], bound_abs=BND[keep], bound_rel=BNDR[keep], chk_r=CHKR[keep], chk_rho=CHKRHO[keep],
                        npair=NPAIR[keep], hist=HIST, nlt1=NLT1, excl_top=EXCL, r2_edges=R2_EDGES, r2_labels=np.array(R2_LABELS),
                        lr_lo=LR_LO, lr_step=LR_STEP, lr_nb=LR_NB, cls=zcls[keep], class_share=z["class_share"],
                        n_main=nc_all, n_dropped=len(dr), dropped_cls=dr["cls"].to_numpy().astype(np.int64),
                        dropped_chr=dr["chr"].to_numpy().astype(np.int64), dropped_pos=dr["pos"].to_numpy().astype(np.int64), dropped_reason=dr["reason"].to_numpy().astype(str))
    print(f"{a.sample}: done, {keep.sum():,} of {nc_all:,} causal variants used, {len(dr)} dropped; total {time.time() - t00:.0f}s", flush=True)


if __name__ == "__main__":
    main()
