#!/usr/bin/env python3
"""QC counts of the variant set and one causal-variant draw per population.
Variant set: results/variant_sets/<POP>_chr{c} (main unrelated beds + HWE mid-p >= 1e-6).
Causal variants: 12,500 per MAF class (0.01-0.05, 0.05-0.10, 0.10-0.20, 0.20-0.50; MAF in the unrelated sample, computed
as in finemap_sim.py), excluding variants within 1 Mb of a chromosome end (first/last variant-set position); class
weights = class shares of the eligible variants. Sampling as in finemap_sim.py (pandas sample per class, seeds recorded).
Outputs: causal/<POP>.npz and .tsv.gz, figure_data/qc_summary.csv
"""
import os
import re
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from finemap_sim import read_bed, MAFB  # noqa: E402

R = "results"
POPS = [  # name, chromosomes, main-bed log pattern, source-QC regex, n_all, n_unrelated, seed
    ("Duroc", "DUR", 18, "public_data/final/bed/SWIM_DUR_scau_unrel_chr{c}.log", r"(\d+) variants loaded", 331, 191, 2026111301),
    ("Holstein bulls", "HOLbull", 29, "cattle/finemap_bed_imp/Holstein_chr{c}.log", r"--extract: (\d+) variants remaining", 480, 247, 2026111302),
    ("Holstein cows", "HOLcow", 29, "cattle/himp/bed/HOLimp_unrel_chr{c}.log", r"(\d+) variants loaded", 6461, 1257, 2026111303),
    ("Human EUR", "EUR", 22, "human/bed/EUR_chr{c}.log", r"(\d+) variants loaded", 633, 525, 2026111304),
]
WINDOW = 1_000_000
qc = []
for name, key, nchr, logpat, rx, nall, nun, seed in POPS:
    src = maf_n = fail = exc = dfc = zv = fin = 0
    info = []
    for c in range(1, nchr + 1):
        log = open(logpat.format(c=c)).read()
        src += int(re.search(rx, log).group(1))
        maf_n += int(re.search(r"(\d+) variants remaining after main filters", log).group(1))
        h = pd.read_csv(f"{R}/variant_sets/{key}_chr{c}.hardy", sep="\t")
        f_ = h["MIDP"].to_numpy() < 1e-6
        fail += f_.sum(); exc += (f_ & (h["O(HET_A1)"] > h["E(HET_A1)"])).sum(); dfc += (f_ & (h["O(HET_A1)"] < h["E(HET_A1)"])).sum()
        n = h[["HOM_A1_CT", "HET_A1_CT", "TWO_AX_CT"]].sum(axis=1)
        zv += int((~f_ & ((h["HOM_A1_CT"] == n) | (h["HET_A1_CT"] == n) | (h["TWO_AX_CT"] == n))).sum())
        g, pos = read_bed(f"{R}/variant_sets/{key}_chr{c}")
        assert (g >= 0).all(), "missing genotypes"
        bim = pd.read_csv(f"{R}/variant_sets/{key}_chr{c}.bim", sep=r"\s+", header=None, dtype={1: str, 4: str, 5: str})
        assert len(bim) == len(h) - f_.sum(), "HWE filter count mismatch"
        fin += len(pos)
        x = g.astype(np.float32)
        p = x.mean(axis=1) / 2; maf = np.minimum(p, 1 - p)
        ok = (pos - pos[0] >= WINDOW) & (pos[-1] - pos >= WINDOW)
        info.append(pd.DataFrame({"chr": c, "idx": np.arange(len(pos)), "pos": pos, "id": bim[1], "a1": bim[4], "a2": bim[5],
                                  "maf": maf, "ok": ok}))
    info = pd.concat(info, ignore_index=True)
    info["cls"] = np.searchsorted(MAFB, info["maf"], side="right") - 1
    elig = info[info["ok"] & (info["cls"] >= 0) & (info["cls"] <= 3)]
    share = (elig.groupby("cls").size() / len(elig)).reindex(range(4)).to_numpy()
    rng = np.random.default_rng(seed)
    sel = pd.concat([s.sample(n=12500, random_state=int(rng.integers(1 << 31))) for _, s in elig.groupby("cls")])
    sel = sel.sort_values(["chr", "idx"]).drop(columns="ok")
    sel.to_csv(f"{R}/causal/{key}.tsv.gz", sep="\t", index=False)
    np.savez(f"{R}/causal/{key}.npz", chr=sel["chr"].to_numpy(), idx=sel["idx"].to_numpy(), pos=sel["pos"].to_numpy(),
             maf=sel["maf"].to_numpy(), cls=sel["cls"].to_numpy(), class_share=share, seed=seed, n_eligible=len(elig))
    qc.append({"population": name, "n_all": nall, "n_unrelated": nun, "n_after_source_qc": src, "n_after_maf": maf_n,
               "n_hwe_fail": int(fail), "n_hwe_fail_excess": int(exc), "n_hwe_fail_deficit": int(dfc), "n_zero_var": zv,
               "n_final": fin, "causal_seed": seed})
    assert maf_n - fail == fin
    print(f"{name}: final {fin:,}; eligible {len(elig):,}; class shares {np.round(share, 3)}; causal {len(sel):,}", flush=True)
q = pd.DataFrame(qc)
q.to_csv(f"{R}/figure_data/qc_summary.csv", index=False)
print(q.to_string(index=False))
