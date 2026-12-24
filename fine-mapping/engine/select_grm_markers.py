#!/usr/bin/env python3
"""GRM markers by a simple emulation of a 50K SNP chip (Section S17.2):
autosomal biallelic SNVs (single-base REF and ALT, position not shared with another variant), MAF >= 5% within the
sample, one at random per 50-kb bin (fixed seed). Writes per-chromosome extract lists and a summary line."""
import sys
import numpy as np
import pandas as pd
sample, pattern, c0, c1, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
rng = np.random.default_rng(20261113)
tot = 0
for c in range(c0, c1 + 1):
    b = pd.read_csv(pattern.format(c=c) + ".bim", sep=r"\s+", header=None, dtype={1: str, 4: str, 5: str})
    f = pd.read_csv(pattern.format(c=c) + ".afreq", sep="\t")
    assert (f["ID"].to_numpy() == b[1].to_numpy()).all()
    p = f["ALT_FREQS"].to_numpy(); maf = np.minimum(p, 1 - p)
    snv = (b[4].str.len() == 1) & (b[5].str.len() == 1)
    uniq = ~b[3].duplicated(keep=False)
    ok = (snv & uniq).to_numpy() & (maf >= 0.05)
    d = pd.DataFrame({"id": b[1], "bin": b[3] // 50000})[ok]
    d = d.sample(frac=1, random_state=int(rng.integers(1 << 31))).drop_duplicates("bin").sort_index()
    d["id"].to_csv(f"{out}_chr{c}.txt", index=False, header=False)
    tot += len(d)
print(f"{sample}: {tot} GRM markers (emulated 50K chip)")
