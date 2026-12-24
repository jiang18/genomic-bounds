#!/usr/bin/env python3
"""Summary of the LOCO simulations and LD-score profiles (Sections S17.3 and S17.4).

Per causal variant at least 2 Mb from a chromosome end (q/h2 values, L = autosomal assembly length in kb):
  near_kb = 4000 * (l_adj(+-2 Mb) - floor * (m(+-2 Mb) - 1)) / m(+-2 Mb)      exact, bias-adjusted, local density
  far_kb  = sum over bands 2-5, 5-10, 10-20, > 20 Mb of len_B * (mean_B - floor)  sparse, uniform per bp
  q_bg/h2 = (near_kb + max(far_kb, 0)) / L    (whole chromosome; main)
  q_bg/h2 (+-2 Mb only) = near_kb / L
  share beyond +-2 Mb = far_kb / (near_kb + far_kb)
LD-score profile: cumulative bias-adjusted, floor-corrected score at +-2/5/10/20 Mb and whole chromosome, in kb at the
population-constant density rho = mean m(+-1 Mb) / 2000 kb; band contributions len_B * (mean_B - floor).
k*: from engine/simulate_loco_limit.py, same criterion, bootstrap and MAF weighting as lambda* (engine/summary_utils.star_table).
Outputs (results/figure_data/): loco_{kstar,curves,ldscore_profile,diagnostics}.csv. The background PVE used in the paper is
computed by compute_background_pve.py, and the effect-size requirement by loco_requirement.py.
"""
import os
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from summary_utils import star_table, wq, wshare, qbg_from_ldfar, GROUPS, WIN, LG  # noqa: E402

R = "results"
FD = f"{R}/figure_data"
DBG = {"pig": 10000, "cattle": 10000, "human": 1000}          # background window (kb) of simulate_loco_limit.py
POPS = [("Duroc", "DUR", "pig"), ("Holstein bulls", "HOLbull", "cattle"),
        ("Holstein cows", "HOLcow", "cattle"), ("Human EUR", "EUR", "human")]
MBG = [("1e4", 10000), ("1e5", 100000)]
BANDS = ["2-5 Mb", "5-10 Mb", "10-20 Mb", ">20 Mb"]
BOOT, SEED = 200, 2026111351


def paths(key):
    return f"{R}/loco/ldfar/{key}.npz", f"{R}/loco/ldw/{key}.npz", f"{R}/idealized/{key}.npz", \
        {m: f"{R}/loco/sim/{key}_m{mv}.npz" for m, mv in MBG}


def summarize(pop, key, sp, rng):
    fz, fw, ffm, fsim = paths(key)
    z, fm = np.load(fz), np.load(ffm)
    w = fm["class_share"]
    n = int(z["n"]); fl = float(z["inter_r2adj"].mean()); fl_se = float(z["inter_r2adj"].std(ddof=1) / np.sqrt(len(z["inter_r2adj"])))
    qd = qbg_from_ldfar(z, sp)
    k, cls, near_cnt, near_kb, mean, band_kb, far_kb = (qd[x] for x in ["keep", "cls", "near_cnt", "near_kb", "mean", "band_kb", "far_kb"])
    q_whole, q_2mb, share_far = qd["q_whole"], qd["q_2mb"], qd["share_far"]
    Mb, lenb = z["M"][k][:, 1:], z["len_kb"][k][:, 1:]
    rho = z["m_1Mb"].mean() / 2000.0
    cum = np.column_stack([near_cnt, near_cnt[:, None] + np.cumsum(Mb * (mean - fl), 1)]) / rho
    out = {k_: [] for k_ in ["qbg", "prof", "kstar", "curves", "thr", "nbg", "diag"]}
    q3 = lambda v, sel: {f"{nm}": wq(v, cls, w, q, sel) for nm, q in [("median", 0.5), ("p10", 0.1), ("p90", 0.9)]}
    for g, sel in zip(GROUPS, [None, 0, 1, 2, 3]):
        r = {"population": pop, "maf_class": g, "n_causal_used": int(len(cls) if sel is None else (cls == sel).sum()),
             "floor_r2adj": fl, "L_kb": LG[sp]}
        for nm, v in [("qbg_h2_whole", q_whole), ("qbg_h2_2mb", q_2mb), ("share_beyond_2mb", share_far),
                      ("near_kb", near_kb), ("far_kb", far_kb)]:
            r.update({f"{nm}_{q}": val for q, val in q3(v, sel).items()})
        r["qbg_pct_h2_0.3_median"] = 100 * 0.3 * r["qbg_h2_whole_median"]
        out["qbg"].append(r)
        for j, wn in enumerate(["±2 Mb", "±5 Mb", "±10 Mb", "±20 Mb", "whole chromosome"]):
            out["prof"].append({"population": pop, "maf_class": g, "kind": "cumulative", "window": wn, **{f"{q}_kb": v for q, v in q3(cum[:, j], sel).items()}})
        for j, b in enumerate(BANDS):
            out["prof"].append({"population": pop, "maf_class": g, "kind": "band", "window": b, **{f"{q}_kb": v for q, v in q3(band_kb[:, j], sel).items()}})
    # k*
    ks = {}
    lam_share = {}
    for m, _ in MBG:
        s = np.load(fsim[m])
        tab, sh, grid = star_table(s["P"], s["lams"], s["cls"], s["class_share"], s["xs"], rng, boot=BOOT)
        for t in tab:
            out["kstar"].append({"population": pop, "M_bg": m, "maf_class": t["maf_class"], "window": t["window"],
                                 "window_kb": t["window_kb"], "k_star": t["star"], "ci_lo": t["ci_lo"], "ci_hi": t["ci_hi"],
                                 "ceiling": t["ceiling"], "n_causal": t["n_causal"]})
        ks[m] = {t["window"]: t for t in tab if t["maf_class"] == "all"}
        for gi, g in enumerate(GROUPS):
            for x, wn in enumerate(WIN):
                out["curves"] += [{"population": pop, "M_bg": m, "maf_class": g, "window": wn, "k": kv, "share_localized": v}
                                  for kv, v in zip(grid, sh[gi, :, x])]
        # check: share localized at k = 1e4 vs at lambda = 1e4 (same causal variants)
        rows = s["src_row"]
        PA = fm["P"][rows][:, np.argmin(abs(fm["lams"] - 1e4)), :] >= 0.9
        PK = s["P"][:, np.argmin(abs(s["lams"] - 1e4)), :] >= 0.9
        c_ = s["cls"]
        lam_share[m] = max(abs(wshare(PA[:, x], c_, w, sel) - wshare(PK[:, x], c_, w, sel))
                           for x in range(PA.shape[1]) for sel in [None, 0, 1, 2, 3])
        lam_share[m + "_n"] = len(rows)
    # diagnostics
    mt = z["m_chr"].sum()
    vb = np.isfinite(z["mean"][:, 0])
    ex, spr = z["exact_val_0p25_2Mb"][vb], (z["M"][:, 0] * z["mean"][:, 0])[vb]
    far20 = (lenb * mean).sum(1)
    far5 = (lenb * np.nan_to_num(z["mean_small"][k][:, 1:], nan=0.0)).sum(1)
    # panel noise within the simulated background window (chance r2 ~ 1/(n-1) per pair, plus the floor) vs genuine LD
    if DBG[sp] == 10000:
        gen = near_cnt + (Mb[:, :2] * (mean[:, :2] - fl)).sum(1); mD = z["m_2Mb"][k] + Mb[:, :2].sum(1)
    else:
        lw = np.load(fw); xk = list(lw["xkb"]); kk = lw["end_dist"] >= 2e6
        S = lw["S"][kk][:, xk.index(1000)]; M = lw["M"][kk][:, xk.index(1000)].astype(float)
        gen = 1 + S * (n - 1) / (n - 2) - (M - 1) / (n - 2) - max(fl, 0) * (M - 1); mD = M
    out["diag"].append({"population": pop, "n": n, "n_causal_ge_2mb_from_end": int(k.sum()), "M_tot": int(mt),
                        "floor_r2adj": fl, "floor_se": fl_se, "one_over_n": 1 / n,
                        "validation_corr_0.25_2mb": float(np.corrcoef(ex, spr)[0, 1]),
                        "validation_sparse_over_exact_median": float(np.median(spr) / np.median(ex)),
                        "pool5000_over_20000_far_median": float(np.median(far5) / np.median(far20)),
                        "pool5000_vs_20000_far_corr": float(np.corrcoef(far5, far20)[0, 1]),
                        "background_window_kb": DBG[sp], "noise_over_genuine_sampling": float(np.median(mD / (n - 1) / gen)),
                        "noise_over_genuine_sampling_plus_floor": float(np.median((mD / (n - 1) + max(fl, 0) * mD) / gen)),
                        "max_abs_share_k1e4_minus_share_lambda1e4_M1e4": lam_share["1e4"],
                        "max_abs_share_k1e4_minus_share_lambda1e4_M1e5": lam_share["1e5"],
                        "n_causal_k_sim_M1e4": lam_share["1e4_n"], "n_causal_k_sim_M1e5": lam_share["1e5_n"]})
    return out


rng = np.random.default_rng(SEED)
acc = None
for pop, key, sp in POPS:
    o = summarize(pop, key, sp, rng)
    acc = o if acc is None else {k_: acc[k_] + o[k_] for k_ in acc}
    print(pop, "done", flush=True)
for k_, f in {"prof": "loco_ldscore_profile", "kstar": "loco_kstar", "curves": "loco_curves", "diag": "loco_diagnostics"}.items():
    pd.DataFrame(acc[k_]).to_csv(f"{FD}/{f}.csv", index=False, float_format="%.5g", na_rep="NA")
print(pd.DataFrame(acc["diag"]).T.to_string())
