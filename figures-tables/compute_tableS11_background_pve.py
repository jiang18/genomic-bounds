"""
compute_tableS11_background_pve.py
----------------------------------
Supplementary Table 11: r-bar^2_i (the mean r^2 between variant i and the
variants on its chromosome) and the background PVE it implies.

Input (--data_dir, default ../fine-mapping/results/background_pve):
  rbar2_per_variant.csv.gz  r-bar^2 of the 50,000 sampled variants of each
                            population (bias-adjusted, baseline-corrected,
                            negative estimates kept), its part from variants
                            within +-2 Mb, M_chr, and MAF-class weights

Conventions:
  q_bg,i = h^2_chr r-bar^2_i, with h^2_chr = h^2 M_chr / M (h^2 divided among
  chromosomes in proportion to their numbers of variants); h^2 = 0.3.
  N_ncp30: N at which the background alone gives a LOCO NCP of 30,
  30 / (c_LOCO q_bg,i), c_LOCO = 1 / (1 - h^2 (1 - M_chr / M)); infinite for
  estimates of zero or below.
  "all" weights the four MAF classes by their genome-wide shares.

Usage (from inside figures-tables/):
    python compute_tableS11_background_pve.py --out tables/tableS11_background_pve.csv
"""
import argparse
import os

import numpy as np
import pandas as pd

H2 = 0.3
POPS = {'Duroc': 191, 'Holstein bulls': 247, 'Holstein cows': 1257,
        'Human EUR': 525}
MAF = ['all', '0.01-0.05', '0.05-0.10', '0.10-0.20', '0.20-0.50']


def wq(v, w, p):
    o = np.argsort(v)
    c = np.cumsum(w[o]) / w.sum()
    return v[o][np.searchsorted(c, p)]


def sig(x, n=3):
    if not np.isfinite(x):
        return 'n.d.'
    if x == 0:
        return '0'
    e = int(np.floor(np.log10(abs(x))))
    return f'{round(x, n - 1 - e):.{max(0, n - 1 - e)}f}'


def main():
    ap = argparse.ArgumentParser(description='Supplementary Table 11.')
    ap.add_argument('--data_dir',
                    default='../fine-mapping/results/background_pve')
    ap.add_argument('--out', default='tables/tableS11_background_pve.csv')
    a = ap.parse_args()
    d = pd.read_csv(os.path.join(a.data_dir, 'rbar2_per_variant.csv.gz'))
    rows = []
    for pop, n in POPS.items():
        g = d[d.population == pop]
        M = g.groupby('chr').M_chr.first().sum()
        wt = (g.class_weight / g.groupby('maf_class').maf.transform('size'))
        for maf in MAF:
            k = np.ones(len(g), bool) if maf == 'all' else \
                (g.maf_class == maf).to_numpy()
            s, w = g[k], wt[k].to_numpy()
            r, near = s.rbar2.to_numpy(), s.rbar2_2mb.to_numpy()
            share = (s.M_chr / M).to_numpy()
            q = H2 * share * r
            c = 1 / (1 - H2 * (1 - share))
            N30 = np.where(q > 0, 30 / (c * np.where(q > 0, q, 1)), np.inf)
            rows.append({
                'population': pop, 'individuals': n, 'maf_class': maf,
                'rbar2_median': sig(wq(r, w, .5)),
                'rbar2_mean': sig(np.average(r, weights=w)),
                'rbar2_p10': sig(wq(r, w, .1)),
                'rbar2_p90': sig(wq(r, w, .9)),
                'rbar2_within_2Mb_median': sig(wq(near, w, .5)),
                'share_rbar2_zero_or_below':
                    f'{w[r <= 0].sum() / w.sum():.3f}',
                'q_bg_h2_0.3_median_pct': sig(100 * wq(q, w, .5)),
                'N_for_background_NCP_30_h2_0.3_median':
                    sig(wq(N30, w, .5)),
            })
    out = pd.DataFrame(rows)
    out.to_csv(a.out, index=False)
    print(out.to_string(index=False))


if __name__ == '__main__':
    main()
