#!/usr/bin/env python3
"""Summary of the idealized simulations (main runs; the runs of the checks in Section S18 are added when present).
For each run, MAF class (4 classes + "all", combined with the MAF-class weights) and window:
  lambda*  = lambda at which the share of causal variants with E[P_X] >= 0.9 reaches 0.5 (log-linear interpolation,
             finemap_summary.lam_at); not reached (NA) when the ceiling exceeds 0.5,
  CI       = 2.5/97.5 percentiles of 200 bootstrap resamples of causal variants within MAF class (NA if > 2.5% of the
             resamples do not reach 0.5),
  ceiling  = share with E[P_X] < 0.9 at lambda = 1e4,
  share_lambda30 = share with E[P_X] >= 0.9 at lambda = 30 (log-linear interpolation).
Outputs (results/): figure_data/lambda_star.csv, figure_data/localized_curves.csv,
figure_data/proxy_summary.csv (share with a proxy at r2 >= 0.999 at distance >= 5 kb within the +-1 Mb candidate
window, from the engine's K counts; the 1-2 Mb columns come from check_distant_proxies.py and are merged in when present),
idealized/checks.txt.
"""
import os
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from summary_utils import star_table, CL, wlab  # noqa: E402

R = "results"
POPS = [("Duroc", "DUR"), ("Holstein bulls", "HOLbull"), ("Holstein cows", "HOLcow"), ("Human EUR", "EUR")]
RUNS = [(p, "main", f"{R}/idealized/{k}.npz") for p, k in POPS]
RUNS += [("Holstein cows", f"cows_n{n}_d1", f"{R}/sample_size/HOLcow_n{n}.npz") for n in (191, 247, 525)]
RUNS += [(p, "pm2mb", f"{R}/candidate_region/{k}_pm2mb.npz") for p, k in POPS if k in ("DUR", "HOLbull")]   # + "pm1mb_same"
RUNS += [("Holstein bulls", "bulls_n191_d1", f"{R}/equal_size/HOLbull_n191.npz"), ("Human EUR", "eur_n191_d1", f"{R}/equal_size/EUR_n191.npz")]
BOOT, SEED, LAM_MAX = 200, 2026111321, 1e4


def summarize(pop, run, z, rng):
    w, cls = z["class_share"], z["cls"]
    idx = [np.where(cls == k)[0] for k in range(4)]
    tab, s, lams = star_table(z["P"], z["lams"], cls, w, z["xs"], rng, boot=BOOT, grid_max=LAM_MAX)
    nx = s.shape[2]
    rows = [{"population": pop, "run": run, **{k: v for k, v in r.items() if k not in ("star", "share_ref")},
             "lambda_star": r["star"], "share_lambda30": r["share_ref"]} for r in tab]
    crow = [{"population": pop, "run": run, "maf_class": g, "window": wlab(z["xs"][x]), "window_kb": int(z["xs"][x]) // 1000,
             "lambda": l, "share_localized": v} for gi, g in enumerate(["all"] + CL) for x in range(nx) for l, v in zip(lams, s[gi, :, x])]
    # proxy share: r2 >= 0.999 (kt index 3) at distance >= 5 kb (kx index 0)
    assert z["kx"][0] == 5000 and z["kt"][3] == 0.999
    has = z["K"][:, 0, 3] >= 1
    pc = [has[i].mean() for i in idx]
    prow = [{"population": pop, "maf_class": "all", "share_r2_0999_beyond5kb": float(np.dot(w, pc))}]
    prow += [{"population": pop, "maf_class": c, "share_r2_0999_beyond5kb": v} for c, v in zip(CL, pc)]
    # sanity: share at lambda = 1e4 recomputed directly from P equals 1 - ceiling
    direct = np.dot(w, [(z["P"][i][:, np.argmin(abs(z["lams"] - 1e4)), :] >= 0.9).mean(axis=0) for i in idx])
    dev = float(np.max(np.abs(direct - (1 - np.array([r["ceiling"] for r in rows[:nx]])))))
    return rows, crow, prow, dev


rng = np.random.default_rng(SEED)
rows, crow, prow, san = [], [], [], []
for pop, run, f in RUNS:
    if not os.path.exists(f):
        continue
    z = np.load(f)
    r_, c_, p_, dev = summarize(pop, run, z, rng)
    rows += r_; crow += c_
    if run == "pm2mb":   # the +-1 Mb main run restricted to the same causal variants (stored per-variant results)
        zm = dict(np.load(dict((p, f_) for p, r, f_ in RUNS if r == "main")[pop]))
        key = {(c, i): j for j, (c, i) in enumerate(zip(zm["chr"], zm["idx"]))}
        sel = np.array([key[(c, i)] for c, i in zip(z["chr"], z["idx"])])
        zs = {k_: (v[sel] if k_ in ("P", "K", "ncand", "chr", "pos", "maf", "cls", "id", "idx") else v) for k_, v in zm.items()}
        r2_, c2_, _, _ = summarize(pop, "pm1mb_same", zs, rng)
        rows += r2_; crow += c2_
    if run == "main":
        prow += p_
    san.append(f"{pop} {run}: n_causal {len(z['cls']):,}; max |share(1e4) from P - (1 - ceiling)| = {dev:.1e}; "
               f"NaN in P: {int(np.isnan(z['P']).sum())}; dropped absent {int(z['n_dropped_absent'])}, end {int(z['n_dropped_end'])}")
    print(san[-1], flush=True)
t = pd.DataFrame(rows)[["population", "run", "maf_class", "window", "window_kb", "lambda_star", "ci_lo", "ci_hi", "ceiling",
                        "share_lambda30", "n_causal"]]
fd = f"{R}/figure_data"
t.to_csv(f"{fd}/lambda_star.csv", index=False, float_format="%.5g", na_rep="NA")
pd.DataFrame(crow).to_csv(f"{fd}/localized_curves.csv", index=False, float_format="%.5g")
ps = pd.DataFrame(prow)
c3f = f"{R}/candidate_region/metric_1to2mb.csv"
if os.path.exists(c3f):
    ps = ps.merge(pd.read_csv(c3f), on=["population", "maf_class"], how="left")
ps.to_csv(f"{fd}/proxy_summary.csv", index=False, float_format="%.4g", na_rep="NA")
open(f"{R}/idealized/checks.txt", "w").write("\n".join(san) + "\n")

fmt = lambda v: "n.r." if not np.isfinite(v) else f"{v:,.0f}"
for g in ["all", "0.20-0.50"]:
    s = t[(t.run == "main") & (t.maf_class == g)]
    print(f"\nMAF {g}: lambda* [CI] (ceiling)")
    s = s.assign(cell=[f"{fmt(a)} [{fmt(lo)}-{fmt(hi)}] ({c:.2f})" for a, lo, hi, c in zip(s.lambda_star, s.ci_lo, s.ci_hi, s.ceiling)])
    print(s.pivot(index="window", columns="population", values="cell").reindex([wlab(x) for x in (0, 5e3, 1e4, 2.5e4, 5e4, 1e5)]).to_string())
print("\nshare_lambda30 (all / common):")
print(t[(t.run == "main") & t.maf_class.isin(["all", "0.20-0.50"])].pivot_table(index="window", columns=["population", "maf_class"],
      values="share_lambda30").reindex([wlab(x) for x in (0, 5e3, 1e4, 2.5e4, 5e4, 1e5)]).round(3).to_string())
print("\n", ps.to_string(index=False))
