#!/usr/bin/env python3
"""Summary of the pair-level full-GRM check (engine/check_fullgrm_pairs.py) for Duroc, Holstein bulls and Holstein cows.
Per pair (causal i, candidate j, r = r_ij) and h2, with contrast e = (x_i - r x_j)/sqrt(1 - r2):
  true    = K_ii(1 - R_V^2)/N = c_i - K_ij^2/(N^2 c_j)           (evidence per N beta^2)
  c_e     = e'V^-1 e/N = (c_i - 2 r k + r2 c_j)/(1 - r2),   d = x_j'V^-1 e/N = (k - r c_j)/sqrt(1 - r2)
  identity: true = (1 - r2)(c_e - d^2/c_j)
  contrast form / true = (1 - r2) c_e / true (>= 1);  d^2/(c_j c_e) is the dropped term's relative size
References: c-bar_Eq4 = sum gamma w / N; c-bar_causal = class-weighted mean K_ii/N over all 50,000 causal variants
(= fullgrm_runs.csv cbar, used by P2); tr(V^-1)/N = mean w;  w = 1/(h2 gamma + 1 - h2).
Outputs: figure_data/fullgrm_contrast_pairs.csv, fullgrm/crossterm/pairs_checks.txt
"""
import numpy as np
import pandas as pd

R = "results"
SAMPLES = [("Duroc", "DUR", 2026111441), ("Holstein bulls", "HOLbull", 2026111442), ("Holstein cows", "HOLcow", 2026111443)]
E = [0.5, 0.8, 0.9, 0.95, 0.99, 0.999, 1.0]
LAB = ["[0.5,0.8)", "[0.8,0.9)", "[0.9,0.95)", "[0.95,0.99)", "[0.99,0.999)", "[0.999,0.9999]"]
runs = pd.read_csv(f"{R}/figure_data/fullgrm_runs.csv")
rows, chk = [], []
for S, key, seed in SAMPLES:
    d = np.load(f"{R}/fullgrm/crossterm/pairs_{key}.npz")
    gam, H2, N = d["gam"], d["H2"], int(d["N"])
    r = d["r"]; r2 = r * r; rb = np.searchsorted(E, r2, "right") - 1
    chk.append(f"{S}: seed {seed}; N {N}; {len(d['pick']):,} causal sampled, {len(np.unique(d['t'])):,} with >= 1 pair; "
               f"{len(r):,} pairs; per r2 bin {np.bincount(rb, minlength=6).tolist()}")
    for j, h in enumerate(H2):
        w = 1 / (h * gam + 1 - h)
        eq4, trN = float(np.sum(gam * w) / N), float(w.mean())
        cbc = float(runs[(runs["sample"] == S) & np.isclose(runs.h2, h)].cbar.iloc[0])
        ci, cj, k = d["ci"][:, j], d["cj"][:, j], d["kij"][:, j]
        true = ci - k * k / cj
        ce = (ci - 2 * r * k + r2 * cj) / (1 - r2)
        dd = (k - r * cj) / np.sqrt(1 - r2)
        ident = float(np.max(np.abs(true - (1 - r2) * (ce - dd * dd / cj)) / true))
        form = (1 - r2) * ce / true
        rel = dd * dd / (cj * ce)
        cbp = float(ci.mean())                                     # pair-weighted (definition of the earlier Duroc table)
        chk.append(f"  h2 {h}: identity max rel err {ident:.1e}; min form/true {form.min():.7f}; max c_e(1-h2) {(ce * (1 - h)).max():.4f}; "
                   f"cbar Eq4 {eq4:.4f}, causal {cbc:.4f}, pair-weighted {cbp:.4f}; tr(V^-1)/N {trN:.4f}")
        for b, lab in list(enumerate(LAB)) + [(None, "all")]:
            m = np.ones(len(r), bool) if b is None else rb == b
            if not m.any():
                continue
            q = lambda v, p: float(np.percentile(v[m], p))
            rows.append({"sample": S, "h2": h, "r2_bin": lab, "n_pairs": int(m.sum()), "n_causal": len(np.unique(d["t"][m])),
                         "cbar_eq4": eq4, "cbar_causal": cbc, "trVinv_over_N": trN,
                         "dterm_rel_median": q(rel, 50), "dterm_rel_p90": q(rel, 90),
                         "form_over_true_median": q(form, 50), "form_over_true_p90": q(form, 90),
                         "form_over_true_p99": q(form, 99), "form_over_true_min": float(form[m].min()),
                         "ce_x_1mh2_max": float((ce[m] * (1 - h)).max()),
                         "ce_over_cbar_causal_median": q(ce / cbc, 50), "ce_over_cbar_causal_p10": q(ce / cbc, 10),
                         "ce_over_cbar_causal_p90": q(ce / cbc, 90), "share_ce_lt_cbar_causal": float((ce[m] < cbc).mean()),
                         "ce_over_cbar_eq4_median": q(ce / eq4, 50), "share_ce_lt_cbar_eq4": float((ce[m] < eq4).mean()),
                         "ce_over_trN_median": q(ce / trN, 50), "share_ce_gt_trN": float((ce[m] > trN).mean()),
                         "ce_over_cbar_pairweighted_median": q(ce / cbp, 50), "share_ce_lt_cbar_pairweighted": float((ce[m] < cbp).mean())})
    del d
T = pd.DataFrame(rows)
T.to_csv(f"{R}/figure_data/fullgrm_contrast_pairs.csv", index=False, float_format="%.5g")
open(f"{R}/fullgrm/crossterm/pairs_checks.txt", "w").write("\n".join(chk) + "\n")
print("\n".join(chk))
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
for cols in [["dterm_rel_median", "form_over_true_median", "form_over_true_p90", "form_over_true_p99", "ce_x_1mh2_max"],
             ["ce_over_cbar_causal_median", "share_ce_lt_cbar_causal", "ce_over_trN_median", "share_ce_gt_trN",
              "ce_over_cbar_pairweighted_median", "share_ce_lt_cbar_pairweighted"]]:
    print(T[T.h2.isin([0.1, 0.3, 0.9])].set_index(["sample", "h2", "r2_bin"])[cols].round(4).to_string())
