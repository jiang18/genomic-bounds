#!/usr/bin/env python3
"""Fine-mapping simulation under the idealized single-effect bound, for a fixed list of causal variants (Section S17.1).
The engine is finemap_sim.work itself (imported, unchanged); only the causal selection differs: causal variants come
from results/causal/<POP>.npz and are located in the bed by variant ID (position checked), so the
same list works for subsets of individuals and for the +-2 Mb candidate region. lambda grid 1..1e4, 8 per decade.
Output: npz in the finemap_sim.py format (P, K, ncand, chr, pos, maf, cls, lams, xs, kx, kt, class_share, ...), with
maf = MAF in this bed, idx = bed row within the chromosome, cls = the MAF-class label.
Usage: simulate_idealized.py --bed-pattern 'dir/POP_chr{c}' --chroms 1-18 --causal causal/POP.npz --causal-tsv causal/POP.tsv.gz
                      --out out.npz [--window 1000000] [--min-end-dist 1000000] [--procs 100] [--seed S]
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import argparse
import multiprocessing as mp
import sys
import time
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import finemap_sim as F  # noqa: E402

F.LAMS = 10 ** np.arange(0, 4.00001, 1 / 8)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bed-pattern", required=True); ap.add_argument("--chroms", required=True)
    ap.add_argument("--causal-tsv", required=True); ap.add_argument("--class-share-npz", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--window", type=int, default=1000000)
    ap.add_argument("--min-end-dist", type=int, default=1000000, help="causal variants at least this far from a chromosome end")
    ap.add_argument("--reps", type=int, default=200); ap.add_argument("--procs", type=int, default=100)
    ap.add_argument("--seed", type=int, required=True)
    a = ap.parse_args()
    F.ARGS = argparse.Namespace(window=a.window, reps=a.reps)
    cz = pd.read_csv(a.causal_tsv, sep="\t", dtype={"id": str, "a1": str, "a2": str})
    share = np.load(a.class_share_npz)["class_share"]
    lo_c, hi_c = (int(v) for v in a.chroms.split("-"))
    rng = np.random.default_rng(a.seed)
    res_p, res_k, res_n, meta, drop = [], [], [], [], {"absent_or_maf": 0, "end_dist": 0}
    t00 = time.time()
    for c in range(lo_c, hi_c + 1):
        s = cz[cz["chr"] == c]
        if s.empty:
            continue
        t0 = time.time()
        g, pos = F.read_bed(a.bed_pattern.format(c=c))
        assert (g >= 0).all(), "missing genotypes"
        bim = pd.read_csv(a.bed_pattern.format(c=c) + ".bim", sep=r"\s+", header=None, dtype={4: str, 5: str})
        # match by variant ID (unique in the variant set; position + allele set is not unique in 1000 Genomes, where
        # e.g. 1:828389:A:AT and 1:828389:AT:A are distinct records), then check position
        bim[1] = bim[1].astype(str)
        assert not bim[1].duplicated().any(), "duplicate variant IDs in bim"
        key = dict(zip(bim[1], range(len(bim))))
        idx = np.array([key.get(k, -1) for k in s["id"].astype(str)])
        assert (pos[idx[idx >= 0]] == s["pos"].to_numpy()[idx >= 0]).all(), "position mismatch for matched IDs"
        drop["absent_or_maf"] += int((idx < 0).sum())
        s, idx = s[idx >= 0], idx[idx >= 0]
        ok = (pos[idx] - pos[0] >= a.min_end_dist) & (pos[-1] - pos[idx] >= a.min_end_dist)
        drop["end_dist"] += int((~ok).sum())
        s, idx = s[ok], idx[ok]
        o = np.argsort(idx); s, idx = s.iloc[o], idx[o]
        assert np.all(np.diff(idx) > 0)
        x = g[idx].astype(np.float32); p = x.mean(axis=1) / 2; maf = np.minimum(p, 1 - p)
        F.G_CHR, F.POS_CHR = g, pos
        chunks = np.array_split(np.arange(len(idx)), max(1, min(len(idx), a.procs * 4)))
        tasks = [(idx[ch], int(rng.integers(1 << 31))) for ch in chunks if len(ch)]
        with mp.get_context("fork").Pool(min(a.procs, len(tasks))) as pool:
            for (ch_idx, p_, k_, n_), ch in zip(pool.imap(F.work, tasks), [ch for ch in chunks if len(ch)]):
                res_p.append(p_); res_k.append(k_); res_n.append(n_)
                meta.append(pd.DataFrame({"chr": c, "idx": ch_idx, "pos": pos[ch_idx], "maf": maf[ch], "cls": s["cls"].to_numpy()[ch],
                                          "id": s["id"].to_numpy()[ch]}))
        print(f"chr{c}: {len(idx):,} causal variants, {len(pos):,} candidates, {time.time() - t0:.0f}s", flush=True)
    m = pd.concat(meta, ignore_index=True)
    np.savez_compressed(a.out, P=np.concatenate(res_p), K=np.concatenate(res_k), ncand=np.concatenate(res_n),
                        chr=m["chr"].to_numpy(), idx=m["idx"].to_numpy(), pos=m["pos"].to_numpy(), maf=m["maf"].to_numpy(), cls=m["cls"].to_numpy(),
                        id=m["id"].to_numpy().astype(str), lams=F.LAMS, xs=F.XS, kx=F.KX, kt=F.KT, class_share=share,
                        reps=a.reps, window=a.window, seed=a.seed, n_dropped_absent=drop["absent_or_maf"],
                        n_dropped_end=drop["end_dist"])
    print(f"done: {len(m):,} causal variants; dropped {drop}; {time.time() - t00:.0f}s", flush=True)


if __name__ == "__main__":
    main()
