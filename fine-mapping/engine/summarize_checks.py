#!/usr/bin/env python3
"""Summary of the checks in Section S18 (sample size, equal sample size, and candidate region).
Runs summarize_idealized.py, which adds the runs of the checks to eta_star.csv and localized_curves.csv, and writes:
  figure_data/refsize_summary.csv        eta*, ceiling, and share localized at eta = 30 for nested subsets of the cows
  figure_data/equaln_summary.csv         the same for all four populations at n = 191 and at their full n
  candidate_region/pm2mb_vs_pm1mb.tsv                  +-2 Mb vs +-1 Mb candidate region, on the same causal variants
  candidate_region/metric_1to2mb.csv                   strong proxies 1-2 Mb away
"""
import os
import subprocess
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from summary_utils import GROUPS  # noqa: E402

R = "results"
FD = f"{R}/figure_data"
POPS = [("Duroc", "DUR"), ("Holstein bulls", "HOLbull"), ("Holstein cows", "HOLcow"), ("Human EUR", "EUR")]

# ---- strong proxies 1-2 Mb away
rows = []
for pop, k in POPS:
    f = f"{R}/candidate_region/{k}_metric.npz"
    if not os.path.exists(f):
        continue
    z = np.load(f)
    for g, j in zip(GROUPS, range(5)):
        rows.append({"population": pop, "maf_class": g, **{f"share_1to2mb_r2_{str(t).replace('0.', '0')}": float(z["share"][ti, j])
                                                           for ti, t in enumerate(z["thr"])},
                     "n_causal_ge_2mb_from_end": int(z["eligible"].sum() if j == 0 else (z["eligible"] & (z["cls"] == j - 1)).sum())})
if rows:
    m = pd.DataFrame(rows)
    m.to_csv(f"{R}/candidate_region/metric_1to2mb.csv", index=False, float_format="%.4g")
    print(m[m.maf_class.isin(["all", "0.20-0.50"])].to_string(index=False))

# ---- eta* tables
subprocess.run([sys.executable, "engine/summarize_idealized.py"], check=True, stdout=subprocess.DEVNULL)
ls = pd.read_csv(f"{FD}/eta_star.csv")

# ---- sample size (nested subsets of the cows)
cow = ls[(ls.population == "Holstein cows") & ls.run.isin(["main", "cows_n191_d1", "cows_n247_d1", "cows_n525_d1"])].copy()
if cow.run.nunique() > 1:
    cow["n"] = cow.run.map({"main": 1257, "cows_n191_d1": 191, "cows_n247_d1": 247, "cows_n525_d1": 525})
    cow["draw"] = np.where(cow.n == 1257, "full", "1")
    drop = {1257: 0, **{n: int(np.load(f"{R}/sample_size/HOLcow_n{n}.npz")["n_dropped_absent"]) for n in (191, 247, 525)}}
    cow["n_causal_dropped"] = cow.n.map(drop)
    cow = cow.sort_values(["n", "maf_class", "window_kb"])
    cow[["n", "draw", "maf_class", "window", "window_kb", "eta_star", "ceiling", "share_eta30",
         "n_causal_dropped", "n_causal"]].assign(ceiling=lambda d: d.ceiling.map("{:.6f}".format)).to_csv(f"{FD}/refsize_summary.csv", index=False, float_format="%.5g", na_rep="NA")
    print(cow[cow.maf_class == "all"].pivot(index="window", columns="n", values="eta_star").round(0).to_string())
    print(cow[cow.maf_class == "all"].pivot(index="window", columns="n", values="ceiling").round(3).to_string())

# ---- candidate region: +-2 Mb vs +-1 Mb (same causal variants)
c3 = ls[ls.run.isin(["pm2mb", "pm1mb_same"])]
if len(c3):
    p = c3.pivot_table(index=["population", "maf_class", "window", "window_kb"], columns="run",
                       values=["eta_star", "ceiling", "share_eta30"]).reset_index()
    p.columns = ["_".join(c).strip("_") for c in p.columns]
    p["ratio_eta_star_2mb_1mb"] = p.eta_star_pm2mb / p.eta_star_pm1mb_same
    p = p.sort_values(["population", "maf_class", "window_kb"])
    p.to_csv(f"{R}/candidate_region/pm2mb_vs_pm1mb.tsv", sep="\t", index=False, float_format="%.5g", na_rep="NA")
    print(p[p.maf_class.isin(["all", "0.20-0.50"])].to_string(index=False))

# ---- equal sample size (n = 191)
EQUAL_N = [("Duroc", 191, "main", None), ("Holstein bulls", 247, "main", None), ("Holstein bulls", 191, "bulls_n191_d1", f"{R}/equal_size/HOLbull_n191.npz"),
           ("Holstein cows", 1257, "main", None), ("Holstein cows", 191, "cows_n191_d1", f"{R}/sample_size/HOLcow_n191.npz"),
           ("Human EUR", 525, "main", None), ("Human EUR", 191, "eur_n191_d1", f"{R}/equal_size/EUR_n191.npz")]
if all(f is None or os.path.exists(f) for *_, f in EQUAL_N):
    out = []
    for pop, n, run, f in EQUAL_N:
        e = ls[(ls.population == pop) & (ls.run == run)].copy()
        e.insert(1, "n", n)
        e["n_causal_dropped"] = 0 if f is None else int(np.load(f)["n_dropped_absent"])
        out.append(e)
    eq = pd.concat(out)
    eq[["population", "n", "run", "maf_class", "window", "window_kb", "eta_star", "ceiling", "share_eta30",
        "n_causal_dropped", "n_causal"]].assign(ceiling=lambda d: d.ceiling.map("{:.6f}".format)).to_csv(f"{FD}/equaln_summary.csv", index=False, float_format="%.5g", na_rep="NA")
