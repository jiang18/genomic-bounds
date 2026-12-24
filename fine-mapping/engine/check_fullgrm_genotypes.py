#!/usr/bin/env python3
"""Check that each unpruned bed (results/fullgrm/bed) has exactly the variant-set variants in
the same order (ID and position; allele coding may be flipped), no missing genotypes and no zero-variance variant, and that
the unrelated sample is contained in the unpruned one."""
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, "engine")
from finemap_sim import read_bed  # noqa: E402

R = "results"
ok = True
for k, n in [("DUR", 18), ("HOLcow", 29), ("HOLbull", 29)]:
    zv = 0
    fu = pd.read_csv(f"{R}/fullgrm/bed/{k}_chr1.fam", sep=r"\s+", header=None, dtype=str)
    fr = pd.read_csv(f"{R}/variant_sets/{k}_chr1.fam", sep=r"\s+", header=None, dtype=str)
    if not set(fr[1]) <= set(fu[1]):
        print(f"{k}: unrelated sample not contained in the unpruned sample"); ok = False
    for c in range(1, n + 1):
        a = pd.read_csv(f"{R}/fullgrm/bed/{k}_chr{c}.bim", sep=r"\s+", header=None, dtype={1: str, 4: str, 5: str})
        b = pd.read_csv(f"{R}/variant_sets/{k}_chr{c}.bim", sep=r"\s+", header=None, dtype={1: str, 4: str, 5: str})
        same = len(a) == len(b) and (a[1].values == b[1].values).all() and (a[3].values == b[3].values).all() and \
            (np.sort(a[[4, 5]].values, 1) == np.sort(b[[4, 5]].values, 1)).all()
        if not same:
            print(f"{k} chr{c}: bim differs from the variant set ({len(a)} vs {len(b)})"); ok = False; continue
        g, _ = read_bed(f"{R}/fullgrm/bed/{k}_chr{c}")
        if (g < 0).any():
            print(f"{k} chr{c}: missing genotypes"); ok = False
        zv += int((g == g[:, :1]).all(axis=1).sum())
    print(f"{k}: N = {len(fu)}, unrelated {len(fr)} contained; bims identical to the variant set; zero-variance variants: {zv}")
    ok &= zv == 0
sys.exit(0 if ok else 1)
