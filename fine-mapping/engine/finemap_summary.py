#!/usr/bin/env python3
"""Summaries of finemap_sim.py output.

Mean expected P_X(lambda) over causal variants (genome-wide: MAF classes weighted by their share of variants;
also per MAF class), the lambda at which the mean curve reaches 0.5 and 0.95 (log-linear interpolation), the share
of causal variants whose expected P_X reaches 0.95 at each lambda, and strong-partner counts.
Usage: finemap_summary.py --out <prefix> label=file.npz [...]
"""
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CLS = ["0.01-0.05", "0.05-0.10", "0.10-0.20", "0.20-0.50"]
XLAB = {0: "causal variant itself", 5000: "±5 kb", 10000: "±10 kb", 25000: "±25 kb", 50000: "±50 kb", 100000: "±100 kb"}
COL = ["#0b0b0b", "#2a78d6", "#8a5cc2", "#eb6834", "#1baf7a", "#4a3aa7"]
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#8a8a86", "font.size": 9})


def lam_at(lams, y, target):
    """Smallest lambda at which y(lambda) reaches target (log-linear interpolation); inf if never."""
    k = np.argmax(y >= target)
    if y[k] < target:
        return np.inf
    if k == 0:
        return lams[0]
    x0, x1, y0, y1 = np.log(lams[k - 1]), np.log(lams[k]), y[k - 1], y[k]
    return float(np.exp(x0 + (target - y0) * (x1 - x0) / (y1 - y0)))


def load(f):
    z = np.load(f)
    return {k: z[k] for k in z.files}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("inputs", nargs="+")
    a = ap.parse_args()
    thr_rows, curve_rows, k_rows = [], [], []
    runs = []
    for spec in a.inputs:
        lab, f = spec.split("=", 1)
        z = load(f); runs.append((lab, z))
        P, cls, lams, xs, w = z["P"], z["cls"], z["lams"], z["xs"], z["class_share"]
        groups = [("all (weighted)", None)] + [(CLS[c], c) for c in range(4)]
        for gname, c in groups:
            if c is None:
                mean = sum(w[k] * P[cls == k].mean(axis=0) for k in range(4))          # lambda x X
                frac95 = sum(w[k] * (P[cls == k] >= 0.95).mean(axis=0) for k in range(4))
            else:
                mean = P[cls == c].mean(axis=0); frac95 = (P[cls == c] >= 0.95).mean(axis=0)
            for xi, x in enumerate(xs):
                thr_rows.append({"population": lab, "MAF": gname, "window": XLAB[int(x)],
                                 "lambda_P0.5": lam_at(lams, mean[:, xi], 0.5), "lambda_P0.95": lam_at(lams, mean[:, xi], 0.95),
                                 "P_at_max_lambda": float(mean[-1, xi]),
                                 "lambda_half_of_causal_reach_0.95": lam_at(lams, frac95[:, xi], 0.5),
                                 "lambda_90pct_of_causal_reach_0.95": lam_at(lams, frac95[:, xi], 0.9)})
                for li, lam in enumerate(lams):
                    curve_rows.append({"population": lab, "MAF": gname, "window": XLAB[int(x)], "lambda": lam,
                                       "mean_P": mean[li, xi], "share_causal_P>=0.95": frac95[li, xi]})
        K = z["K"]
        for a_, x in enumerate(z["kx"]):
            for b, t in enumerate(z["kt"]):
                v = K[:, a_, b]
                row = {"population": lab, "partners at distance >=": f"{int(x) // 1000} kb", "r2 >=": t}
                for kk in (1, 2, 5, 10):
                    row[f"P(K>={kk})"] = float(sum(w[c] * (v[cls == c] >= kk).mean() for c in range(4)))
                row["median K"] = float(np.median(v))
                k_rows.append(row)
    thr = pd.DataFrame(thr_rows); thr.to_csv(f"{a.out}.thresholds.tsv", sep="\t", index=False, float_format="%.4g")
    pd.DataFrame(curve_rows).to_csv(f"{a.out}.curves.tsv", sep="\t", index=False, float_format="%.5g")
    kt = pd.DataFrame(k_rows); kt.to_csv(f"{a.out}.partners.tsv", sep="\t", index=False, float_format="%.4g")
    # figure: mean P_X(lambda) per population (genome-wide weighted), one panel per population
    fig, axs = plt.subplots(1, len(runs), figsize=(5.2 * len(runs), 4.2), sharey=True, squeeze=False)
    for ax, (lab, z) in zip(axs[0], runs):
        P, cls, lams, xs, w = z["P"], z["cls"], z["lams"], z["xs"], z["class_share"]
        mean = sum(w[k] * P[cls == k].mean(axis=0) for k in range(4))
        for xi, x in enumerate(xs):
            ax.plot(lams, mean[:, xi], lw=2, color=COL[xi], label=XLAB[int(x)])
        for h in (0.5, 0.95):
            ax.axhline(h, color="#d6d6d2", lw=0.8, zorder=0)
        ax.set_xscale("log"); ax.set_ylim(0, 1.02); ax.set_xlabel("λ = Nβ²"); ax.set_title(lab, fontsize=9.5)
        ax.grid(axis="x", color="#eeeeec", lw=0.6)
    axs[0][0].set_ylabel("expected posterior mass within window")
    axs[0][0].legend(fontsize=8, frameon=False, loc="upper left")
    fig.suptitle("Single-effect fine-mapping: expected posterior mass near the causal variant (candidates within ±1 Mb)", fontsize=10)
    fig.tight_layout(); fig.savefig(f"{a.out}.png", dpi=200)
    with pd.option_context("display.width", 220, "display.max_columns", 20):
        print(thr[thr["MAF"] == "all (weighted)"].round(0).to_string(index=False))
        print(kt.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
