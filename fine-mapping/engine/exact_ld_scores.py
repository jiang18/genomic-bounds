"""LD scores with every variant of each chromosome, computed exactly from the genotypes (used by compute_background_pve.py to check the sampled scores).
For standardized genotypes (n animals), sum over the variants l of chromosome d of r_il^2 = z_i' (Z_d' Z_d) z_i / n^2, so one n x n matrix
per chromosome gives the sum over EVERY variant, for all 50,000 sampled variants. No sampling of partners.
Also, for 400 new random variants (100 per MAF class, chromosome ends included), the same sums pair by pair (direct), with the +-2 Mb part.
Output: work_<key>.npz (S: 50,000 x chromosomes, sum of r^2; m; direct sums)."""
import os, sys, time
os.environ['OPENBLAS_NUM_THREADS'] = '4'
import multiprocessing as mp
import numpy as np, pandas as pd
R = 'results'; O = 'results/background_pve'
CFG = {'DUR': 18, 'HOLbull': 29, 'HOLcow': 29, 'EUR': 22}
CODE = np.array([2, -9, 1, 0], np.int8)
TAB = np.array([[CODE[(b >> 2 * k) & 3] for k in range(4)] for b in range(256)], np.int8)


def z_rows(raw, rows, n):
    g = TAB[np.asarray(raw[rows])].reshape(len(rows), -1)[:, :n]; assert (g >= 0).all()
    x = g.astype(np.float32); x -= x.mean(1, keepdims=True); sd = np.sqrt((x * x).mean(1, keepdims=True)); assert (sd > 0).all()
    return x / sd


def job(a):
    key, c, n = a
    z = np.load(f'{R}/idealized/{key}.npz'); t = np.flatnonzero(z['chr'] == c); idx = z['idx'][t]; cp = z['pos'][t]
    p = f'{R}/variant_sets/{key}_chr{c}'; P = pd.read_csv(p + '.bim', sep=r'\s+', header=None, usecols=[3])[3].to_numpy()
    assert (P[idx] == cp).all() and (np.diff(P) >= 0).all()
    mm = np.memmap(p + '.bed', np.uint8, 'r'); assert mm[:3].tolist() == [108, 27, 1]; raw = mm[3:].reshape(len(P), (n + 3) // 4)
    Zc = z_rows(raw, idx, n); d4 = np.isin(t, SEL); Xd = Zc[d4]; pd_ = cp[d4]; id_ = idx[d4]
    K = np.zeros((n, n)); Dn = np.zeros(d4.sum()); Df = np.zeros(d4.sum()); mn = np.zeros(d4.sum())
    for s in range(0, len(P), 20000):
        r = np.arange(s, min(s + 20000, len(P))); X = z_rows(raw, r, n); K += X.T @ X
        if len(Xd):
            r2 = ((Xd @ X.T / n).astype(float)) ** 2; me = id_[:, None] == r[None]; near = np.abs(P[r][None] - pd_[:, None]) <= 2000000
            Dn += (r2 * (near & ~me)).sum(1); Df += (r2 * ~near).sum(1); mn += (near & ~me).sum(1)
    return c, len(P), t, Zc, K, t[d4], Dn, Df, mn


for key in (sys.argv[1:] or CFG):
    t0 = time.time(); nc = CFG[key]; n = sum(1 for _ in open(f'{R}/variant_sets/{key}_chr1.fam'))
    z = np.load(f'{R}/idealized/{key}.npz'); rng = np.random.default_rng(2026121611)
    SEL = np.sort(np.concatenate([rng.choice(np.flatnonzero(z['cls'] == k), 100, replace=False) for k in range(4)]))
    Z = np.empty((50000, n), np.float32); Ks = {}; m = np.zeros(nc, int); D = np.full((50000, 3), np.nan)
    with mp.get_context('fork').Pool(nc) as pool:
        for c, mc, t, Zc, K, td, Dn, Df, mn in pool.imap_unordered(job, [(key, c, n) for c in range(1, nc + 1)]):
            Z[t] = Zc; Ks[c] = K; m[c - 1] = mc; D[td] = np.c_[Dn, Df, mn]
    S = np.column_stack([np.einsum('ij,ij->i', Z @ Ks[c].astype(np.float32), Z, dtype=float) / n ** 2 for c in range(1, nc + 1)])
    np.savez_compressed(f'{O}/work_{key}.npz', S=S, m=m, n=n, sel=SEL, direct=D[SEL])
    print(key, f'n = {n}, variants {m.sum():,}, {time.time() - t0:.0f}s', flush=True)
