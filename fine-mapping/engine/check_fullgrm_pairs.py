#!/usr/bin/env python3
"""Check of the full-GRM approximation for pairs of variants, one sample (Section S12.2).
For 2,500 random causal variants per MAF class (fixed seed) and every candidate j within +-1 Mb with r2 >= 0.5 and
1 - r2 > 1e-4, stores per pair and h2 (0.1 ... 0.9): c_i = z_i'V^-1 z_i/N, c_j, K_ij/N = z_j'V^-1 z_i/N, with
V = h2 G + (1 - h2) I and G from the GRM markers (fullgrm/grm). Usage:
  check_fullgrm_pairs.py <DUR|HOLbull|HOLcow> <seed> <threads> <out.npz>
Checks: GRM eigenvalues equal fullgrm/npz/<S>_grm.npz; c_i equals the stored K_ii/N in fullgrm/npz/<S>_pairs.npz.
"""
import sys
import time
import numpy as np
sys.path.insert(0, "engine")
from threadpoolctl import threadpool_limits  # noqa: E402
from finemap_sim import read_bed  # noqa: E402

R = "results"
H2 = np.array([0.1, 0.3, 0.5, 0.7, 0.9])
S, SEED, THR, OUT = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
CHR = range(1, 19) if S == "DUR" else range(1, 30)


def std(g):
    assert (g >= 0).all(), "missing genotypes"
    x = g.astype(np.float64)
    x -= x.mean(1, keepdims=True)
    return x / np.maximum(np.sqrt((x * x).mean(1, keepdims=True)), 1e-8)


t0 = time.time()
with threadpool_limits(THR):
    Zg = []
    for c in CHR:
        g = read_bed(f"{R}/fullgrm/grm/{S}_chr{c}")[0]
        g = g[g.std(1) > 0]
        Zg.append(std(g))
    Zg = np.concatenate(Zg)
    M, N = Zg.shape
    gam, U = np.linalg.eigh(Zg.T @ Zg / M)
    del Zg
ref = np.load(f"{R}/fullgrm/npz/{S}_grm.npz")
assert M == int(ref["M_g"]) and np.allclose(np.sort(gam), np.sort(ref["gamma"]), atol=1e-8), "GRM differs from the simulation"
print(f"{S}: N {N}, M_g {M}, GRM matches the simulation; {time.time() - t0:.0f}s", flush=True)
F = 1 / (H2[:, None] * gam[None, :] + 1 - H2[:, None])          # 5 x N
z0 = np.load(f"{R}/fullgrm/npz/{S}_ideal.npz")
cls = z0["cls"]
kref = np.load(f"{R}/fullgrm/npz/{S}_pairs.npz")["kii_over_N"][:, 2:]   # columns h2 0.1 ... 0.9
rng = np.random.default_rng(SEED)
pick = np.sort(np.concatenate([rng.choice(np.where(cls == k)[0], 2500, replace=False) for k in range(4)]))
out = {k: [] for k in ["t", "cls", "r", "dist", "ci", "cj", "kij"]}
civ = np.full((len(cls), 5), np.nan)
maxdev = 0.0
for c in CHR:
    rows = pick[z0["chr"][pick] == c]
    if not len(rows):
        continue
    g, pos = read_bed(f"{R}/fullgrm/bed/{S}_chr{c}")
    with threadpool_limits(THR):
        A = np.empty((len(pos), N))
        for b in range(0, len(pos), 50_000):                    # rows a_l with sum_k a_lk^2 = 1; r_ij = a_i . a_j
            A[b:b + 50_000] = std(g[b:b + 50_000]) @ U / np.sqrt(N)
        del g
        for t in rows:
            i = int(z0["idx"][t]); p = pos[i]
            ci = (A[i] ** 2) @ F.T
            civ[t] = ci
            maxdev = max(maxdev, float(np.max(np.abs(ci / kref[t] - 1))))
            lo, hi = np.searchsorted(pos, p - 1_000_000, "left"), np.searchsorted(pos, p + 1_000_000, "right")
            W = A[lo:hi]; r = W @ A[i]; jj = np.arange(lo, hi)
            s = (r * r >= 0.5) & (jj != i) & (1 - r * r > 1e-4)
            if not s.any():
                continue
            Ws = W[s]; ns = int(s.sum())
            out["t"].append(np.full(ns, t, np.int32)); out["cls"].append(np.full(ns, cls[t], np.int8))
            out["r"].append(r[s]); out["dist"].append(np.abs(pos[jj[s]] - p))
            out["ci"].append(np.repeat(ci[None, :], ns, 0))
            out["cj"].append((Ws ** 2) @ F.T); out["kij"].append(Ws @ (A[i][None, :] * F).T)
    del A
    print(f"chr{c}: {len(rows)} causal, {sum(len(x) for x in out['r']):,} pairs so far, {time.time() - t0:.0f}s", flush=True)
assert maxdev < 1e-6, f"c_i differs from stored K_ii/N: {maxdev}"
print(f"c_i vs stored K_ii/N: max rel dev {maxdev:.1e}", flush=True)
np.savez(OUT, gam=gam, H2=H2, N=N, M_g=M, pick=pick, cls_pick=cls[pick], ci_pick=civ[pick], class_share=z0["class_share"],
         **{k: np.concatenate(v) for k, v in out.items()})
print(f"DONE {time.time() - t0:.0f}s", flush=True)
