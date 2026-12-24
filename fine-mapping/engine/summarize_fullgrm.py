#!/usr/bin/env python3
"""Summary of engine/simulate_fullgrm.py outputs (results/fullgrm/npz).
lambda*, ceiling and CIs as for the idealized runs (P_X >= 0.9 for half of the causal variants, MAF-class weights, lambda <= 1e4,
log-linear interpolation, 200 bootstrap resamples within MAF class, CI only when >= 97.5% of resamples reach lambda*);
share at lambda = 30 log-linear in lambda. Comparisons on the same causal variants, with the idealized values in the unrelated sample recomputed from
the stored per-variant results (idealized/<POP>.npz, matched by bed index); ratio CIs from the same bootstrap resamples
for numerator and denominator (paired):
  approximation = full (h2) / ideal_insample;  relatedness = ideal_insample / ideal in the unrelated sample;  net = full (h2) / ideal in the unrelated sample.
Writes figure_data/fullgrm_{runs,pair_ratio,lambda_star,comparisons}.csv, fullgrm/checks.tsv, fullgrm/monotonicity.tsv.
"""
import os
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from finemap_summary import lam_at  # noqa: E402

R = "results"
NPZ, FD = f"{R}/fullgrm/npz", f"{R}/figure_data"
SAMPLES = [("DUR", "Duroc"), ("HOLbull", "Holstein bulls"), ("HOLcow", "Holstein cows")]
H2 = [0.1, 0.3, 0.5, 0.7, 0.9]
SET = ["ideal"] + [f"h{h}" for h in H2]
CL = ["0.01-0.05", "0.05-0.10", "0.10-0.20", "0.20-0.50"]
WL = ["itself", "±5 kb", "±10 kb", "±25 kb", "±50 kb", "±100 kb"]
BOOT, PT, LMAX, REF = 200, 0.9, 1e4, 30.0


def curve(P, idx, w, sel):
    if sel is None:
        return sum(w[k] * (P[idx[k]] >= PT).mean(axis=0) for k in range(4))
    return (P[idx[sel]] >= PT).mean(axis=0)


def summ(P, lams, idx, w, sel):
    s = curve(P, idx, w, sel)
    return (np.array([lam_at(lams, s[:, x], 0.5) for x in range(s.shape[1])]), 1 - s[-1],
            np.array([np.interp(np.log(REF), np.log(lams), s[:, x]) for x in range(s.shape[1])]))


def ci(b):
    fin = np.isfinite(b)
    return tuple(np.percentile(b[fin], [2.5, 97.5])) if fin.mean() >= 0.975 else (np.nan, np.nan)


def hquant(cnt, q, lo, step, nb):
    cs = np.cumsum(cnt); n = cs[-1]
    if n <= 0:
        return np.nan
    b = int(np.searchsorted(cs, q * n))
    if b == 0:
        return 10 ** lo
    if b >= nb + 1:
        return 10 ** (lo + nb * step)
    frac = (q * n - cs[b - 1]) / cnt[b]
    return 10 ** (lo + (b - 1 + frac) * step)


runs, pairs, lstar, comp, sanity = [], [], [], [], []
for s, name in SAMPLES:
    if not os.path.exists(f"{NPZ}/{s}_pairs.npz"):
        print(f"skip {s} (not done)"); continue
    g = np.load(f"{NPZ}/{s}_grm.npz"); pr = np.load(f"{NPZ}/{s}_pairs.npz")
    zs = {k: np.load(f"{NPZ}/{s}_{k}.npz") for k in SET}
    z0 = zs["ideal"]; cls, w = z0["cls"], z0["class_share"]
    keep = z0["lams"] <= LMAX * (1 + 1e-9); lams = z0["lams"][keep]
    Ps = {k: zs[k]["P"][:, keep, :] for k in SET}
    idx = [np.where(cls == k)[0] for k in range(4)]
    ncls = np.array([len(i) for i in idx])
    # idealized runs (unrelated sample) restricted to the same causal variants, for paired ratio CIs
    zm = np.load(f"{R}/idealized/{s}.npz")
    key = {(c, i): j for j, (c, i) in enumerate(zip(zm["chr"], zm["idx"]))}
    mrow = np.array([key[(c, i)] for c, i in zip(z0["chr"], z0["idx"])])
    assert (zm["cls"][mrow] == cls).all()
    keepm = zm["lams"] <= LMAX * (1 + 1e-9)
    Pm = zm["P"][mrow][:, keepm, :]; lamsm = zm["lams"][keepm]
    assert np.allclose(lamsm, lams)
    # ---- runs ----
    gam = np.sort(g["gamma"]); nnull = int((gam < 1e-8).sum()); gn = gam[nnull:]
    kii = pr["kii_over_N"]                       # cols: ideal, 1e-6, H2
    cbar = [float(sum(w[k] * kii[idx[k], 2 + j].mean() for k in range(4))) for j in range(len(H2))]
    for j, h in enumerate(H2):
        runs.append({"sample": name, "N": int(g["N"]), "M_g": int(g["M_g"]), "grm_rule": "emulated_50K", "h2": h,
                     "cbar": cbar[j], "gamma_min": gn[0], "gamma_p05": np.percentile(gn, 5), "gamma_median": np.median(gn),
                     "gamma_p95": np.percentile(gn, 95), "gamma_max": gn[-1], "n_causal": len(cls)})
    # ---- pair ratio ----
    hist, nl = pr["hist"], pr["nlt1"]; lo, step, nb = float(pr["lr_lo"]), float(pr["lr_step"]), int(pr["lr_nb"])
    rlab = [str(x) for x in pr["r2_labels"]]
    for j, h in enumerate(H2):
        for mc, sel in [("all", None)] + [(c, k) for k, c in enumerate(CL)]:
            for b, rl in enumerate(rlab):
                if sel is None:
                    wc = w / ncls
                    cnt = sum(wc[k] * hist[j, k, b] for k in range(4)); npair = int(sum(hist[j, k, b].sum() for k in range(4)))
                    flt = sum(wc[k] * nl[j, k, b] for k in range(4)) / cnt.sum() if cnt.sum() > 0 else np.nan
                else:
                    cnt = hist[j, sel, b].astype(float); npair = int(cnt.sum())
                    flt = nl[j, sel, b] / npair if npair else np.nan
                pairs.append({"sample": name, "h2": h, "maf_class": mc, "r2_bin": rl, "n_pairs": npair,
                              "rho_median": hquant(cnt, 0.5, lo, step, nb), "rho_p10": hquant(cnt, 0.1, lo, step, nb),
                              "rho_p90": hquant(cnt, 0.9, lo, step, nb), "frac_rho_lt1": flt})
    # ---- lambda* and comparisons (same bootstrap resamples for all settings and the main run) ----
    rng = np.random.default_rng(2026111411)
    bidx = [[rng.choice(i, len(i)) for i in idx] for _ in range(BOOT)]
    for mc, sel in [("all", None)] + [(c, k) for k, c in enumerate(CL)]:
        est, boots = {}, {}
        for k in SET + ["main"]:
            P = Pm if k == "main" else Ps[k]
            est[k] = summ(P, lams, idx, w, sel)
            boots[k] = np.array([[lam_at(lams, sb[:, x], 0.5) for x in range(6)] for sb in (curve(P, bi, w, sel) for bi in bidx)])
        for k in SET:
            ls, ce, sh = est[k]
            for x, wl in enumerate(WL):
                lci = ci(boots[k][:, x])
                lstar.append({"sample": name, "statistic": "ideal_insample" if k == "ideal" else "full",
                              "h2": np.nan if k == "ideal" else float(k[1:]), "maf_class": mc, "window": wl,
                              "lambda_star": ls[x] if np.isfinite(ls[x]) else np.nan, "ci_lo": lci[0], "ci_hi": lci[1],
                              "ceiling": ce[x], "share_lambda30": sh[x]})
        for x, wl in enumerate(WL):
            pl, ps = est["main"][0][x], est["main"][2][x]
            for k in SET[1:]:
                for cname, num, den, denv, dens in [("approximation", k, "ideal", est["ideal"][0][x], est["ideal"][2][x]),
                                                    ("net", k, "main", pl, ps)]:
                    num_v = est[num][0][x]
                    rr = num_v / denv if np.isfinite(num_v) and np.isfinite(denv) else np.nan
                    rb = boots[num][:, x] / boots[den][:, x]
                    rci = ci(rb) if np.isfinite(rr) else (np.nan, np.nan)
                    comp.append({"sample": name, "comparison": cname, "h2": float(k[1:]), "maf_class": mc, "window": wl,
                                 "lambda_star_num": num_v, "lambda_star_den": denv, "ratio": rr, "ratio_ci_lo": rci[0],
                                 "ratio_ci_hi": rci[1], "share30_num": est[num][2][x], "share30_den": dens,
                                 "share30_diff": est[num][2][x] - dens})
            num_v, denv = est["ideal"][0][x], pl
            rr = num_v / denv if np.isfinite(num_v) and np.isfinite(denv) else np.nan
            rci = ci(boots["ideal"][:, x] / boots["main"][:, x]) if np.isfinite(rr) else (np.nan, np.nan)
            comp.append({"sample": name, "comparison": "relatedness", "h2": np.nan, "maf_class": mc, "window": wl,
                         "lambda_star_num": num_v, "lambda_star_den": denv, "ratio": rr, "ratio_ci_lo": rci[0], "ratio_ci_hi": rci[1],
                         "share30_num": est["ideal"][2][x], "share30_den": ps, "share30_diff": est["ideal"][2][x] - ps})
    # ---- sanity checks ----
    dc = pr["dropped_cls"]
    why = pr["dropped_reason"] if "dropped_reason" in pr.files else np.array(["absent"] * len(dc))
    sh1e4 = max(float(np.max(np.abs(curve(Ps[k], idx, w, sel)[-1] - (1 - summ(Ps[k], lams, idx, w, sel)[1]))))
                for k in SET for sel in [None, 0, 1, 2, 3])
    sanity.append({"sample": name, "N": int(g["N"]), "M_g": int(g["M_g"]), "mean_diag_G": float(g["mean_diag"]),
                   "max_abs_share_1e4_minus_1_minus_ceiling": sh1e4,
                   "n_eigen_lt_1e-8": nnull, "n_causal_main": int(pr["n_main"]), "n_causal_used": len(cls),
                   "n_dropped": int(pr["n_dropped"]), "dropped_by_class": ",".join(str(int((dc == k).sum())) for k in range(4)),
                   "dropped_absent": int((why == "absent").sum()), "dropped_zero_variance": int((why == "zero_variance").sum()),
                   "grm_markers_zero_variance_removed": int(g["n_const_removed"]) if "n_const_removed" in g.files else 0,
                   "h2_1e-6_max_abs_RV_minus_R": float(pr["chk_r"].max()), "h2_1e-6_max_abs_rho_minus_1": float(pr["chk_rho"].max()),
                   "bound_max_violation_over_N_per_1mh2": float(pr["bound_abs"].max()),
                   "bound_max_rel_violation_1mr2_gt_1e-6": float(np.nanmax(pr["bound_rel"])),
                   "pairs_r2ge0.999_1mr2_le_1e-4_excluded": int(pr["excl_top"].sum()),
                   "median_candidates": int(np.median(z0["ncand"])), "median_pairs_r2ge0.5": float(np.median(pr["npair"]))})
os.makedirs(FD, exist_ok=True)
pd.DataFrame(runs).to_csv(f"{FD}/fullgrm_runs.csv", index=False, float_format="%.5g")
pd.DataFrame(pairs).to_csv(f"{FD}/fullgrm_pair_ratio.csv", index=False, float_format="%.5g")
L = pd.DataFrame(lstar); L.to_csv(f"{FD}/fullgrm_lambda_star.csv", index=False, float_format="%.5g", na_rep="NA")
C = pd.DataFrame(comp); C.to_csv(f"{FD}/fullgrm_comparisons.csv", index=False, float_format="%.5g")
S = pd.DataFrame(sanity); S.to_csv(f"{R}/fullgrm/checks.tsv", sep="\t", index=False, float_format="%.4g")
# monotonicity in h2: rho median per r2 bin (all MAF) and lambda*_full / lambda*_ideal per window (all MAF)
Pq = pd.DataFrame(pairs); mono = []
for name in Pq["sample"].unique():
    for rl, d in Pq[(Pq["sample"] == name) & (Pq.maf_class == "all")].groupby("r2_bin"):
        v = d.sort_values("h2").rho_median.to_numpy()
        mono.append({"sample": name, "quantity": "rho_median", "cell": rl, "values_h2_0.1_to_0.9": " ".join(f"{x:.4g}" for x in v),
                     "monotone": "increasing" if np.all(np.diff(v) >= 0) else "decreasing" if np.all(np.diff(v) <= 0) else "no"})
    for wl, d in C[(C["sample"] == name) & (C.maf_class == "all") & (C.comparison == "approximation")].groupby("window"):
        v = d.sort_values("h2").ratio.to_numpy()
        fin = np.isfinite(v)
        mono.append({"sample": name, "quantity": "lambda_full_over_ideal", "cell": wl, "values_h2_0.1_to_0.9": " ".join(f"{x:.4g}" for x in v),
                     "monotone": ("increasing" if np.all(np.diff(v) >= 0) else "decreasing" if np.all(np.diff(v) <= 0) else "no") if fin.all() else "n.r. cells"})
M = pd.DataFrame(mono); M.to_csv(f"{R}/fullgrm/monotonicity.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(S.T.to_string(header=False))
print(pd.DataFrame(runs)[["sample", "h2", "cbar"]].pivot(index="sample", columns="h2", values="cbar").round(3).to_string())
for mc in ["all", "0.20-0.50"]:
    c = C[(C.maf_class == mc)]
    print(f"\nMAF {mc}: ratio lambda* (approximation = full/ideal; relatedness = ideal/unrelated; net = full/unrelated)")
    c = c.assign(cell=[f"{r:.2f}" if np.isfinite(r) else "n.r." for r in c.ratio], hh=c.h2.fillna(0))
    print(c.pivot_table(index=["sample", "comparison", "hh"], columns="window", values="cell", aggfunc="first")[WL].to_string())
