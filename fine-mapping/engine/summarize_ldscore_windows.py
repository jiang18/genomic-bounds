#!/usr/bin/env python3
"""Windowed LD scores of the simulated causal variants (from engine/ldscore_windows.py), for comparing populations.

For causal variant i and window +-X:
  l_i(X)     = sum of r2_ij over MAF >= 1% variants j with |pos_j - pos_i| <= X, including i itself (in-sample r2)
  l_adj_i(X) = same with the LDSC bias-adjusted r2 - (1 - r2) / (n - 2) (Bulik-Sullivan et al. 2015), as n differs
Density normalization, one constant per population: rho = mean number of variants within +-1 Mb of the causal
variants / 2000 kb (variants per kb). l(X) / rho is in kb: the length of perfectly linked sequence equivalent to the
LD score (maximum 2X). The +-2 Mb window (a long-range check) uses only causal variants >= 2 Mb from a chromosome end.
Summaries are medians and means per MAF class, and over all classes with the genome-wide MAF-class weights of the
simulation (i.e. for a random MAF >= 1% variant).
Usage: summarize_ldscore_windows.py --out prefix 'label|n|ldscore.npz|sim.npz' [...]
"""
import argparse
import numpy as np
import pandas as pd

SHOW = [5, 10, 25, 50, 100, 250, 500, 1000, 2000]
lab_w = lambda x: f"±{x // 1000} Mb" if x >= 1000 else f"±{x} kb"
CL = ["0.01-0.05", "0.05-0.10", "0.10-0.20", "0.20-0.50"]
ap = argparse.ArgumentParser()
ap.add_argument("--out", required=True)
ap.add_argument("inputs", nargs="+")
a = ap.parse_args()


def summarize(v, cls, w, sel):
    """(median, mean); sel None = all classes weighted by w (each class's variants share its weight equally)"""
    if sel is not None:
        x = v[cls == sel]
        return float(np.median(x)), float(x.mean())
    wt = np.array([w[c] / (cls == c).sum() for c in range(4)])[cls]
    o = np.argsort(v)
    med = float(v[o][np.searchsorted(np.cumsum(wt[o]) / wt.sum(), 0.5)])
    return med, float(sum(w[c] * v[cls == c].mean() for c in range(4)))


summ = []
for spec in a.inputs:
    lab, n, fl, fs = spec.split("|")
    n = int(n)
    f, s = np.load(fl), np.load(fs)
    assert (f["pos"] == s["pos"]).all() and (f["chr"] == s["chr"]).all(), f"{lab}: causal variants differ"
    xkb = list(f["xkb"])
    S, M, cls, w = f["S"], f["M"].astype(float), f["cls"], s["class_share"]
    rho = M[:, xkb.index(1000)].mean() / 2000.0
    tab = pd.DataFrame({"chr": f["chr"], "pos": f["pos"], "maf": f["maf"], "maf_class": cls, "end_dist": f["end_dist"]})
    for k, x in enumerate(xkb):
        tab[f"m {lab_w(x)}"] = M[:, k].astype(int)
        tab[f"l {lab_w(x)}"] = 1 + S[:, k]
        tab[f"l_adj {lab_w(x)}"] = 1 + S[:, k] * (n - 1) / (n - 2) - (M[:, k] - 1) / (n - 2)
    tab.to_csv(f"{a.out}_{lab.split(' (')[0].replace(' ', '_')}.tsv", sep="\t", index=False, float_format="%.5g")
    for x in SHOW:
        keep = (tab.end_dist >= 2000000).to_numpy() if x == 2000 else np.ones(len(tab), bool)
        for g, sel in [("all", None)] + [(c, j) for j, c in enumerate(CL)]:
            for kind in ["l", "l_adj"]:
                med, mean = summarize(tab[f"{kind} {lab_w(x)}"].to_numpy()[keep], cls[keep], w, sel)
                summ.append({"population": lab, "n": n, "density_per_kb": rho, "window": lab_w(x), "MAF": g,
                             "score": kind, "n_causal": int(keep.sum() if sel is None else (keep & (cls == sel)).sum()),
                             "median": med, "mean": mean, "median_kb": med / rho, "mean_kb": mean / rho})
t = pd.DataFrame(summ)
t.to_csv(a.out + "_summary.tsv", sep="\t", index=False, float_format="%.5g")
print("density (variants/kb):", t.groupby("population", sort=False).density_per_kb.first().round(2).to_dict())
cols = [lab_w(x) for x in SHOW]
for g in ["all"] + CL:
    x = t[(t.MAF == g) & (t.score == "l_adj")]
    print(f"\nMAF {g}: median bias-adjusted LD score / density, kb of perfect-LD equivalent (maximum 2X)")
    wide = x.pivot(index="population", columns="window", values="median_kb")
    print(wide.reindex(columns=cols).reindex(list(dict.fromkeys(x.population))).round(1).to_string())
