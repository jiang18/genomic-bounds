"""
compute_tableS12_loco.py
------------------------
Supplementary Table 12: LOCO fine-mapping threshold ratio kappa*(X) and the
LOCO threshold relative to the GWAS detection floor (revision Part B).

Inputs (--data_dir, default ../fine-mapping/results/figure_data):
  (--qbg_dir, default ../fine-mapping/results/background_pve)
  loco_threshold.csv  kappa*(X) (column `k_star`) with CI, old-definition
                      ceiling, median q_bg (r-bar^2 averaged over variants,
                      negative estimates kept), LOCO threshold, q_min, ratio;
                      M_bg = 1e4 (main) and 1e5 (check); all causal variants
  (--data_dir)
  loco_kstar.csv      kappa*(X) with CI per MAF class; used to cross-check
                      the CIs (maf_class == 'all')

Rows: four populations x six windows (causal variant itself, +-5 ... +-100 kb).
Columns (M_bg = 1e4 unless stated; PVE at h^2 = 0.3):
  population, X_kb (0 = the causal variant itself)
  kappa_star, kappa_star_ci_lo, kappa_star_ci_hi
                       kappa*(X); n.d. when not defined (ceiling below 0.5)
  ceiling              share of causal variants localized (E[P_X] >= 0.9) at
                       kappa = 1e4 (= 1 - the data file's old `ceiling`)
  kappa_star_Mbg_1e5   kappa*(X) with 1e5 background variants (check)
  median_qbg_pct       median q_bg (% PVE at h^2 = 0.3)
  loco_requirement_pct kappa* x median q_bg (%)
  q_min_pct            GWAS detection floor 30 h^2 / M_e (%)
  requirement_over_q_min  LOCO requirement / q_min

Usage (from inside figures-tables/; on Windows set PYTHONIOENCODING=utf-8):
    python compute_tableS12_loco.py \
        --data_dir ../fine-mapping/results/figure_data \
        --qbg_dir ../fine-mapping/results/background_pve \
        --out tables/tableS12_loco.csv
"""

import argparse
import os

import numpy as np
import pandas as pd

DEFAULT_DATA = '../fine-mapping/results/figure_data'
DEFAULT_QBG = '../fine-mapping/results/background_pve'
POPS = ['Duroc', 'Holstein bulls', 'Holstein cows', 'Human EUR']
WIN_KB = {'itself': 0, '±5 kb': 5, '±10 kb': 10, '±25 kb': 25,
          '±50 kb': 50, '±100 kb': 100}
ND = 'n.d.'


def sig(x, n=3):
    if pd.isna(x) or not np.isfinite(x):
        return ND
    e = int(np.floor(np.log10(abs(x))))
    d = max(0, n - 1 - e)
    return f'{round(x, n - 1 - e):.{d}f}'


def main():
    ap = argparse.ArgumentParser(description='Supplementary Table 12 '
                                 '(LOCO threshold ratio kappa*).')
    ap.add_argument('--data_dir', default=DEFAULT_DATA,
                    help='revision figure_data folder (default: %(default)s)')
    ap.add_argument('--qbg_dir', default=DEFAULT_QBG,
                    help='folder with the q_bg-based loco_threshold.csv '
                         '(default: %(default)s)')
    ap.add_argument('--out', default='tables/tableS12_loco.csv')
    args = ap.parse_args()

    th = pd.read_csv(os.path.join(args.qbg_dir, 'loco_threshold.csv'))
    th['M_bg'] = th['M_bg'].astype(float)
    ks = pd.read_csv(os.path.join(args.data_dir, 'loco_kstar.csv'))
    ks['M_bg'] = ks['M_bg'].astype(float)
    ks = ks[ks.maf_class == 'all']

    m = th.merge(ks[['population', 'M_bg', 'window', 'k_star', 'ci_lo',
                     'ci_hi', 'ceiling']],
                 on=['population', 'M_bg', 'window'], suffixes=('', '_ks'),
                 validate='1:1')
    for a, b in [('k_star', 'k_star_ks'), ('k_star_ci_lo', 'ci_lo'),
                 ('k_star_ci_hi', 'ci_hi'), ('ceiling', 'ceiling_ks')]:
        diff = np.nanmax(np.abs(np.where(np.isinf(m[a]), 0, m[a])
                                - np.where(np.isinf(m[b]), 0, m[b])))
        if diff > 1e-9:
            print(f'WARNING: loco_threshold {a} differs from loco_kstar '
                  f'(max |diff| {diff})')

    # requirement / q_min with M_e (human 7e5 = empirical EIG98,
    # Supplementary Note S15).
    ME = {'Duroc': 4000, 'Holstein bulls': 10000, 'Holstein cows': 10000,
          'Human EUR': 700_000}
    m['threshold_over_q_min'] = m['loco_threshold_pct_h2_0.3'] / (
        m['population'].map(ME).rdiv(100 * 30 * 0.3))
    m['ceiling_new'] = 1.0 - m['ceiling']
    defined = np.isfinite(m['k_star']) & (m['ceiling_new'] >= 0.5)
    if (np.isfinite(m['k_star']) != (m['ceiling_new'] >= 0.5)).any():
        print('WARNING: kappa* finite/inf disagrees with ceiling >= 0.5')
    m.loc[~defined, ['k_star', 'k_star_ci_lo', 'k_star_ci_hi',
                     'loco_threshold_pct_h2_0.3', 'threshold_over_q_min']] \
        = np.nan

    a = m[m.M_bg == 1e4].set_index(['population', 'window'])
    b = m[m.M_bg == 1e5].set_index(['population', 'window'])
    rows = []
    for pop in POPS:
        for w in WIN_KB:
            r, c = a.loc[(pop, w)], b.loc[(pop, w)]
            one = lambda x: ND if pd.isna(x) else f'{x:.1f}'
            rows.append({
                'population': pop,
                'X_kb': WIN_KB[w],
                'kappa_star': one(r['k_star']),
                'kappa_star_ci_lo': ND if pd.isna(r['k_star_ci_lo'])
                else f"{r['k_star_ci_lo']:.1f}",
                'kappa_star_ci_hi': ND if pd.isna(r['k_star_ci_hi'])
                else f"{r['k_star_ci_hi']:.1f}",
                'ceiling': f"{r['ceiling_new']:.3f}",
                'kappa_star_Mbg_1e5': one(c['k_star']),
                'loco_requirement_h2_0.3_pct': sig(r['loco_threshold_pct_h2_0.3']),
                'requirement_over_q_min':
                    ND if pd.isna(r['threshold_over_q_min'])
                    else f"{r['threshold_over_q_min']:.2f}",
            })
    out = pd.DataFrame(rows)
    os.makedirs(os.path.dirname(args.out) or '.', exist_ok=True)
    out.to_csv(args.out, index=False)
    print(out.to_string(index=False))
    print('wrote', args.out)


if __name__ == '__main__':
    main()
