#!/usr/bin/env python3
"""Is the Holstein bulls' proxy structure an imputation artefact? (chromosome 25)
For the sampled causal variants on BTA25, count candidates (variant-set members within +-1 Mb) with r2 >= 0.999 at
distance >= 5 kb (the engine's K count), once with the Beagle-filled genotypes (variant-set bed) and once with the
observed GQ >= 20 genotypes only (cattle/pgen/gq20.chr25, same 247 bulls and variants), r2 pairwise-complete:
computed over the bulls observed at both variants. Reports the share with such a proxy per MAF class and for all MAF.
Outputs: results/figure_data/imputation_check.csv, imputation/c4_per_variant.tsv.gz
"""
import os
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from finemap_sim import read_bed  # noqa: E402
from summary_utils import CL  # noqa: E402

R = "results"
z = np.load(f"{R}/idealized/HOLbull.npz")
c25 = z["chr"] == 25
idx, cls, w = z["idx"][c25], z["cls"][c25], z["class_share"]
gf, pos = read_bed(f"{R}/variant_sets/HOLbull_chr25")
go, pos_o = read_bed(f"{R}/imputation/HOLbull_chr25_obs")
bf = pd.read_csv(f"{R}/variant_sets/HOLbull_chr25.bim", sep=r"\s+", header=None, dtype=str)
bo = pd.read_csv(f"{R}/imputation/HOLbull_chr25_obs.bim", sep=r"\s+", header=None, dtype=str)
assert (bf[1].values == bo[1].values).all() and (pos == pos_o).all(), "variant order differs"
assert (gf >= 0).all()
miss_rate = float((go < 0).mean())


def r2_pairwise(gi, G):
    """r2 between one variant (gi) and the rows of G over individuals observed at both (missing = -1)"""
    a = (gi >= 0).astype(np.float64); x = np.where(gi >= 0, gi, 0).astype(np.float64)
    A = (G >= 0).astype(np.float64); X = np.where(G >= 0, G, 0).astype(np.float64)
    n = A @ a
    sx, sxx = A @ (x * a), A @ (x * x * a)
    sy, syy, sxy = X @ a, (X * X) @ a, X @ (x * a)
    with np.errstate(invalid="ignore", divide="ignore"):
        cov = sxy / n - sx * sy / n ** 2
        vx, vy = sxx / n - (sx / n) ** 2, syy / n - (sy / n) ** 2
        r2 = cov * cov / (vx * vy)
    r2[~np.isfinite(r2) | (vx <= 1e-12) | (vy <= 1e-12)] = 0.0
    return np.minimum(r2, 1.0), n


rows = []
for i, c in zip(idx, cls):
    lo = np.searchsorted(pos, pos[i] - 1_000_000, "left"); hi = np.searchsorted(pos, pos[i] + 1_000_000, "right")
    far = np.abs(pos[lo:hi] - pos[i]) >= 5000
    rf, _ = r2_pairwise(gf[i], gf[lo:hi])
    ro, npair = r2_pairwise(go[i], go[lo:hi])
    rows.append({"pos": pos[i], "cls": c, "n_filled": int(np.sum(far & (rf >= 0.999))), "n_observed": int(np.sum(far & (ro >= 0.999))),
                 "obs_call_rate_causal": float((go[i] >= 0).mean()), "median_pairwise_n": float(np.median(npair[far]))})
pv = pd.DataFrame(rows)
# check: the filled count equals the count stored by the simulation (K[:, kx = 5 kb, kt = 0.999])
eng = z["K"][c25][:, 0, 3]
pv["n_engine"] = eng
pv.to_csv(f"{R}/imputation/c4_per_variant.tsv.gz", sep="\t", index=False)
out = []
for gs, col in [("filled", "n_filled"), ("observed", "n_observed")]:
    has = pv[col].to_numpy() >= 1
    pc = [has[cls == k].mean() for k in range(4)]
    out.append({"genotype_set": gs, "maf_class": "all", "share_r2_0999_beyond5kb": float(np.dot(w, pc)), "n_causal": len(pv)})
    out += [{"genotype_set": gs, "maf_class": CL[k], "share_r2_0999_beyond5kb": pc[k], "n_causal": int((cls == k).sum())} for k in range(4)]
o = pd.DataFrame(out)
o.to_csv(f"{R}/figure_data/imputation_check.csv", index=False, float_format="%.4g")
print(o.to_string(index=False))
print(f"observed missing rate (BTA25, 247 bulls): {miss_rate:.3f}; filled count = engine count for "
      f"{(pv.n_filled == pv.n_engine).mean():.4f} of causal variants (max |diff| {np.abs(pv.n_filled - pv.n_engine).max()}); "
      f"median pairwise n: {pv.median_pairwise_n.median():.0f}")
