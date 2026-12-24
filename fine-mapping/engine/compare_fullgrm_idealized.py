#!/usr/bin/env python3
"""Full-GRM requirement relative to the idealized model with the background removed, per unit of N beta^2.
Each causal variant is evaluated at lambda_full = c_i * N beta^2 (c_i = K_ii/N, log-linear interpolation of P on the lambda
grid); the background-removed model has lambda = N beta^2/(1 - h2) on the in-sample ordinary LD (the ideal run).
ratio = (N beta^2 needed by full) / (N beta^2 needed by background-removed) = lambda*_full,Nb2 / (lambda*_ideal (1 - h2)).
Bracket (Equation 16): lower end 1/(1 - h2 cbar_Eq4) (pred_tr); upper end 1/(cbar_causal (1 - h2)) (pred_S12.3), with cbar_causal
class-weighted for "all" (as lambda*). Same criterion as in the idealized runs (lambda <= 1e4).
Writes figure_data/fullgrm_vs_removed.csv."""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from finemap_summary import lam_at  # noqa: E402
R = "results"; D = f"{R}/fullgrm/npz"; H2 = [0.1, 0.3, 0.5, 0.7, 0.9]; PT = 0.9
WL = ["itself", "±5 kb", "±10 kb", "±25 kb", "±50 kb", "±100 kb"]; CL = ["0.01-0.05", "0.05-0.10", "0.10-0.20", "0.20-0.50"]
rows = []
for s, name in [("DUR", "Duroc"), ("HOLbull", "Holstein bulls"), ("HOLcow", "Holstein cows")]:
    g = np.load(f"{D}/{s}_grm.npz"); gam, N = g["gamma"], int(g["N"]); kii = np.load(f"{D}/{s}_pairs.npz")["kii_over_N"]
    z0 = np.load(f"{D}/{s}_ideal.npz"); cls, w, lams = z0["cls"], z0["class_share"], z0["lams"]
    idx = [np.where(cls == k)[0] for k in range(4)]; keep = lams <= 1e4 * (1 + 1e-9); L = lams[keep]; ll = np.log(lams)
    def shares(P):  # P: n x nl x nw -> dict maf_class -> nl x nw share curve
        hit = P >= PT; per = [hit[i].mean(axis=0) for i in idx]
        return {"all": sum(w[k] * per[k] for k in range(4)), **{CL[k]: per[k] for k in range(4)}}
    base = {m: np.array([lam_at(L, sh[:, x], 0.5) for x in range(6)]) for m, sh in shares(z0["P"][:, keep, :]).items()}
    for j, h in enumerate(H2):
        wv = 1 / (h * gam + 1 - h); eq4 = np.sum(gam * wv) / N
        P = np.load(f"{D}/{s}_h{h}.npz")["P"]; c = kii[:, 2 + j]; n, nl, nw = P.shape
        cur = {m: np.zeros((len(L), nw)) for m in ["all"] + CL}
        for a, Lam in enumerate(L):
            x = np.clip(np.log(c * Lam), ll[0], ll[-1]); b = np.clip(np.searchsorted(ll, x) - 1, 0, nl - 2)
            f = ((x - ll[b]) / (ll[b + 1] - ll[b]))[:, None]
            Q = P[np.arange(n), b, :] * (1 - f) + P[np.arange(n), b + 1, :] * f
            for m, sh in shares(Q[:, None, :]).items():
                cur[m][a] = sh[0]
        for m in ["all"] + CL:
            cb = float(sum(w[k] * c[idx[k]].mean() for k in range(4))) if m == "all" else c[idx[CL.index(m)]].mean()
            lb = np.array([lam_at(L, cur[m][:, x], 0.5) for x in range(nw)])
            for x in range(nw):
                ok = np.isfinite(lb[x]) and np.isfinite(base[m][x])
                rows.append({"sample": name, "N": N, "h2": h, "maf_class": m, "window": WL[x],
                             "Nb2_star_full": lb[x] if np.isfinite(lb[x]) else np.nan,
                             "Nb2_star_removed": base[m][x] * (1 - h) if np.isfinite(base[m][x]) else np.nan,
                             "ratio": lb[x] / (base[m][x] * (1 - h)) if ok else np.nan,
                             "pred_tr": 1 / (1 - h * eq4), "pred_S12.3": 1 / (cb * (1 - h)), "cbar_eq4": eq4, "cbar_causal": cb})
T = pd.DataFrame(rows); T.to_csv(f"{R}/figure_data/fullgrm_vs_removed.csv", index=False, float_format="%.5g", na_rep="NA")
pd.set_option("display.width", 250)
t = T[T.maf_class == "all"].assign(cell=lambda d: [f"{v:.2f}" if np.isfinite(v) else "n.r." for v in d.ratio])
print(t.pivot_table(index=["sample", "h2"], columns="window", values="cell", aggfunc="first")[WL].to_string())
print(t.groupby(["sample", "h2"])[["pred_tr", "pred_S12.3"]].first().round(2).to_string())
v = T.dropna(subset=["ratio"]); print(f"\ncells: {len(v)}; pred_tr <= ratio in {np.mean(v.pred_tr <= v.ratio + 1e-9):.3f}; ratio <= pred_S12.3 in {np.mean(v.ratio <= v['pred_S12.3'] + 1e-9):.3f}")
for m in ["all"] + CL:
    u = v[v.maf_class == m]; print(f"  {m}: tr<=obs {np.mean(u.pred_tr <= u.ratio):.3f}, obs<=S12.3 {np.mean(u.ratio <= u['pred_S12.3']):.3f}, n {len(u)}")
