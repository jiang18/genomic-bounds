#!/usr/bin/env python3
"""Additional tables, from the outputs of the simulations and the other summary scripts. Outputs (results/figure_data/):
  proxy_counts.csv              share of causal variants with >= 1 candidate at r2 >= t and distance >= d
  share_at_reference_lambda.csv share with E[P_X] >= 0.9 and mean E[P_X] at lambda = 10, 30, 100, 300, 1e3, 3e3, 1e4
  run_info.csv                  per run: n, causal variants, median candidates, density, MAF-class weights
  datasets.csv                  sources and sample sizes (four populations)
  ldscore_by_window.csv         windowed LD scores of the causal variants (raw and bias-adjusted), +-5 kb to +-2 Mb
  fullgrm_curves.csv            share localized vs lambda (full GRM at five h2; idealized in the same sample)
  grm_eigenvalues.csv           GRM eigenvalues (emulated 50K panel), one row per eigenvalue
"All MAF" combines the classes with the MAF-class weights; for medians, each class's variants share its weight.
"""
import numpy as np
import pandas as pd

R = "results"
FD = f"{R}/figure_data"
CL = ["0.01-0.05", "0.05-0.10", "0.10-0.20", "0.20-0.50"]
POP = {"DUR": "Duroc", "HOLbull": "Holstein bulls", "HOLcow": "Holstein cows", "EUR": "Human EUR"}
NFULL = {"Duroc": 191, "Holstein bulls": 247, "Holstein cows": 1257, "Human EUR": 525}
RUNS = [(POP[k], "main", NFULL[POP[k]], f"{R}/idealized/{k}.npz") for k in POP]
RUNS += [("Holstein cows", f"cows_n{n}_d1", n, f"{R}/sample_size/HOLcow_n{n}.npz") for n in (191, 247, 525)]
RUNS += [("Holstein bulls", "bulls_n191_d1", 191, f"{R}/equal_size/HOLbull_n191.npz"), ("Human EUR", "eur_n191_d1", 191, f"{R}/equal_size/EUR_n191.npz")]
RUNS += [(POP[k], "pm2mb", NFULL[POP[k]], f"{R}/candidate_region/{k}_pm2mb.npz") for k in ("DUR", "HOLbull")]
REF = [10, 30, 100, 300, 1000, 3000, 10000]
wlab = lambda x: "itself" if x == 0 else f"±{int(x) // 1000} kb"


def wmedian(v, cls, w):
    wt = np.array([w[c] / (cls == c).sum() for c in range(4)])[cls]
    o = np.argsort(v, kind="stable")
    return float(v[o][np.searchsorted(np.cumsum(wt[o]) / wt.sum(), 0.5)])


def groups(cls):
    return [("all", None)] + [(c, k) for k, c in enumerate(CL)]


# ---- per-run tables from the npz files (proxy counts, reference-lambda shares, run info)
prow, rrow, irow = [], [], []
zmain = {}
for pop, run, n, f in RUNS:
    z = dict(np.load(f))
    if run == "main":
        zmain[pop] = z
    todo = [(run, z)]
    if run == "pm2mb":   # main +-1 Mb run restricted to the same causal variants (as in summarize_idealized.py)
        zm = zmain[pop]
        key = {(c, i): j for j, (c, i) in enumerate(zip(zm["chr"], zm["idx"]))}
        sel = np.array([key[(c, i)] for c, i in zip(z["chr"], z["idx"])])
        todo.append(("pm1mb_same", {k: (v[sel] if np.ndim(v) and len(v) == len(zm["cls"]) else v) for k, v in zm.items()}))
    for rn, zz in todo:
        cls, w, K = zz["cls"], zz["class_share"], zz["K"]
        idx = [cls == k for k in range(4)]
        for a_, d in enumerate(zz["kx"]):
            for b, t in enumerate(zz["kt"]):
                k = K[:, a_, b]
                for g, s in groups(cls):
                    if s is None:
                        has, med = float(sum(w[j] * (k[idx[j]] >= 1).mean() for j in range(4))), wmedian(k, cls, w)
                    else:
                        has, med = float((k[idx[s]] >= 1).mean()), float(np.median(k[idx[s]]))
                    prow.append({"population": pop, "run": rn, "n": n, "maf_class": g, "min_distance_kb": int(d) // 1000,
                                 "r2_threshold": float(t), "share_with_proxy": has, "median_proxy_count": med,
                                 "n_causal": int(len(cls) if s is None else idx[s].sum())})
        P, lams = zz["P"], zz["lams"]
        keep = lams <= 1e4 * (1 + 1e-9)
        P, lams = P[:, keep, :], lams[keep]
        for g, s in groups(cls):
            if s is None:
                share = sum(w[j] * (P[idx[j]] >= 0.9).mean(axis=0) for j in range(4))
                meanp = sum(w[j] * P[idx[j]].mean(axis=0) for j in range(4))
            else:
                share, meanp = (P[idx[s]] >= 0.9).mean(axis=0), P[idx[s]].mean(axis=0)
            for xi, x in enumerate(zz["xs"]):
                for lr in REF:
                    rrow.append({"population": pop, "run": rn, "n": n, "maf_class": g, "window": wlab(x),
                                 "window_kb": int(x) // 1000, "lambda": lr,
                                 "share_localized": float(np.interp(np.log(lr), np.log(lams), share[:, xi])),
                                 "mean_PX": float(np.interp(np.log(lr), np.log(lams), meanp[:, xi]))})
        dens = float(zz["ncand"].mean() / (2 * int(zz["window"]) / 1000))
        irow.append({"population": pop, "run": rn, "n": n, "n_causal": len(cls), "candidate_window_kb": int(zz["window"]) // 1000,
                     "median_candidates": int(np.median(zz["ncand"])), "density_per_kb": dens,
                     **{f"class_weight_{c}": float(x) for c, x in zip(CL, w)}})
proxy = pd.DataFrame(prow)
refl = pd.DataFrame(rrow)
info = pd.DataFrame(irow)

# checks against the other summary tables
ps = pd.read_csv(f"{FD}/proxy_summary.csv")
m = proxy[(proxy.run == "main") & (proxy.min_distance_kb == 5) & (proxy.r2_threshold == 0.999)].merge(ps, on=["population", "maf_class"])
assert len(m) == 20 and np.allclose(m.share_with_proxy, m.share_r2_0999_beyond5kb, rtol=1e-3, atol=1e-5), "proxy share mismatch"
ls = pd.read_csv(f"{FD}/lambda_star.csv")
m = refl[refl["lambda"] == 30].merge(ls, on=["population", "run", "maf_class", "window"])
assert len(m) == len(ls) and np.allclose(m.share_localized, m.share_lambda30, rtol=1e-3, atol=1e-6), "share_lambda30 mismatch"
m = refl[refl["lambda"] == 10000].merge(ls, on=["population", "run", "maf_class", "window"])
assert np.allclose(m.share_localized, 1 - m.ceiling, atol=1e-4), "ceiling mismatch"

# ---- datasets.csv
ds = pd.DataFrame([
    ("Duroc", "pig", "SWIM public panel (Ding et al. 2023, Commun Biol 6:577); SCAU", "PRJNA842867", "Sscrofa11.1",
     "SHAPEIT4-phased WGS, no missing"),
    ("Holstein bulls", "cattle", "1000 Bull Genomes Run 8 + Run 9 (public)", "ERZ1738264; ERZ14211345", "ARS-UCD1.2",
     "WGS, GQ<20 masked, joint Beagle 5.4 imputation; depth >= 8x"),
    ("Holstein cows", "cattle", "Imputed Holstein cows (Yangzhou University; unpublished)", "EVA PRJEB124190", "ARS-UCD1.2",
     "Beagle 5.4 imputed sequence; typed or DR2 > 0.9"),
    ("Human EUR", "human", "1000 Genomes 30x phased panel, NYGC 20220422 (Byrska-Bishop et al. 2022, Cell)", "1kGP 20220422",
     "GRCh38", "phased WGS"),
], columns=["population", "species", "source", "accession", "assembly", "genotypes"])
qc = pd.read_csv(f"{FD}/qc_summary.csv")
ds = ds.merge(qc[["population", "n_all", "n_unrelated", "n_final"]], on="population")
fg = pd.read_csv(f"{FD}/fullgrm_runs.csv").groupby("sample").N.first()
ds["n_part_d"] = ds.population.map(fg).astype("Int64")
ds["variant_qc"] = "autosomal biallelic SNVs and indels; MAF >= 1% and HWE mid-p >= 1e-6 in the unrelated sample"
ds = ds.rename(columns={"n_unrelated": "n_unrelated_parts_A_C", "n_final": "n_variants"})
assert (ds.n_unrelated_parts_A_C == ds.population.map(NFULL)).all()

# ---- ldscore_by_window.csv
lw = pd.read_csv(f"{R}/ldscore/ldscore_causal_summary.tsv", sep="\t")
lab = {"cows_n191_d1": ("Holstein cows", "cows_n191_d1"), "cows_n247_d1": ("Holstein cows", "cows_n247_d1"),
       "cows_n525_d1": ("Holstein cows", "cows_n525_d1"), "bulls_n191_d1": ("Holstein bulls", "bulls_n191_d1"),
       "eur_n191_d1": ("Human EUR", "eur_n191_d1")}
lw["run"] = [lab.get(p, (p, "main"))[1] for p in lw.population]
lw["population"] = [lab.get(p, (p, "main"))[0] for p in lw.population]
lw["window_kb"] = [int(x[1:-3]) if x.endswith("kb") else 1000 * int(x[1:-3]) for x in lw.window]
lw["score"] = lw.score.map({"l": "raw", "l_adj": "bias_adjusted"})
lw = lw.rename(columns={"MAF": "maf_class", "median": "median_ldscore", "mean": "mean_ldscore",
                        "median_kb": "median_kb_equiv", "mean_kb": "mean_kb_equiv"})
lw = lw[["population", "run", "n", "maf_class", "window", "window_kb", "score", "density_per_kb", "n_causal",
         "median_ldscore", "mean_ldscore", "median_kb_equiv", "mean_kb_equiv"]]

for name, df, fmt in [("proxy_counts", proxy, "%.5g"), ("share_at_reference_lambda", refl, "%.5g"),
                      ("run_info", info, "%.5g"), ("datasets", ds, None), ("ldscore_by_window", lw, "%.5g")]:
    df.to_csv(f"{FD}/{name}.csv", index=False, float_format=fmt, na_rep="NA")
    print(f"{name}.csv: {len(df)} rows")

# ---- fullgrm_curves.csv
fl_ = pd.read_csv(f"{FD}/fullgrm_lambda_star.csv")
crow = []
for S, key in [("Duroc", "DUR"), ("Holstein bulls", "HOLbull"), ("Holstein cows", "HOLcow")]:
    for st, h2 in [("ideal_insample", None)] + [("full", h) for h in (0.1, 0.3, 0.5, 0.7, 0.9)]:
        z = np.load(f"{R}/fullgrm/npz/{key}_{'ideal' if h2 is None else f'h{h2}'}.npz")
        keep = z["lams"] <= 1e4 * (1 + 1e-9)
        P, lams, cls, w = z["P"][:, keep, :], z["lams"][keep], z["cls"], z["class_share"]
        idx = [cls == k for k in range(4)]
        for g, s in groups(cls):
            sh = sum(w[j] * (P[idx[j]] >= 0.9).mean(axis=0) for j in range(4)) if s is None else (P[idx[s]] >= 0.9).mean(axis=0)
            for xi, x in enumerate(z["xs"]):
                for l, v in zip(lams, sh[:, xi]):
                    crow.append({"sample": S, "statistic": st, "h2": h2, "maf_class": g, "window": wlab(x),
                                 "window_kb": int(x) // 1000, "lambda": l, "share_localized": float(v)})
fc = pd.DataFrame(crow)
# check: 1 - share at 1e4 equals the ceiling in fullgrm_lambda_star.csv
m = fc[np.isclose(fc["lambda"], 1e4)].merge(fl_.assign(h2=fl_.h2.astype(float)), on=["sample", "statistic", "maf_class", "window"], how="inner")
m = m[(m.h2_x.isna() & m.h2_y.isna()) | np.isclose(m.h2_x.astype(float), m.h2_y)]
assert len(m) == len(fl_) and np.allclose(1 - m.share_localized, m.ceiling, atol=1e-4), "fullgrm ceiling mismatch"
fc.to_csv(f"{FD}/fullgrm_curves.csv", index=False, float_format="%.5g", na_rep="NA")
print(f"fullgrm_curves.csv: {len(fc)} rows")

# ---- grm_eigenvalues.csv
ev = []
vr = pd.read_csv(f"{FD}/fullgrm_vs_removed.csv")
for S, key in [("Duroc", "DUR"), ("Holstein bulls", "HOLbull"), ("Holstein cows", "HOLcow")]:
    z = np.load(f"{R}/fullgrm/npz/{key}_grm.npz")
    g = np.sort(z["gamma"])[::-1]
    for h2 in (0.1, 0.3, 0.5, 0.7, 0.9):   # check: tr(V^-1) form reproduces pred_tr
        pt = 1 / ((1 - h2) * np.mean(1 / (h2 * g + 1 - h2)))
        ref = vr[(vr["sample"] == S) & np.isclose(vr.h2, h2)].pred_tr.iloc[0]
        assert abs(pt / ref - 1) < 1e-3, (S, h2, pt, ref)
    ev.append(pd.DataFrame({"sample": S, "N": int(z["N"]), "M_g": int(z["M_g"]), "k": np.arange(1, len(g) + 1), "gamma": g}))
ev = pd.concat(ev)
ev.to_csv(f"{FD}/grm_eigenvalues.csv", index=False, float_format="%.8g")
print(f"grm_eigenvalues.csv: {len(ev)} rows")
