"""
compute_table3_finemap.py
-------------------------
Table 3 and Supplementary Table 9: fine-mapping resolution from
whole-genome sequence LD (revision runs of 2026-11-13/15).

Inputs (--data_dir, default ../fine-mapping/results/figure_data):
  lambda_star.csv  - eta*(X) (column `lambda_star`), 95% CI, old-definition
                     ceiling, per population x run x MAF class x window
  datasets.csv     - sample sizes
Only `run == 'main'` rows are used (the four main-text populations).

Revision conventions:
  * eta*(X) is the resolution requirement (the data files call it
    `lambda_star`). It is in NCP units, eta = N beta^2 / (1 - h^2).
  * Ceiling = share of causal variants LOCALIZED (E[P_X] >= 0.9) at
    eta = 1e4 = 1 - the data files' `ceiling` (old definition: share NOT
    localized). eta*(X) is not defined (n.d.) when the ceiling is below 0.5
    (data: inf).
  * Minimum PVE under the idealized single-effect bound (Equation 15):
    eta*(X) (1 - h^2) / N, computed here directly from eta*(X). (The
    `pve_simple_regression_*` and `pve_fullGRM_eq14floor_*` columns of
    thresholds_pve.csv are NOT used: the former is eta*/N without the
    (1 - h^2) factor, the latter is the retired single full-GRM floor.)
  * GWAS detection floor (Equation 10): q_min = 30 h^2 / M_e, with the
    M_e (pig 4,000; cattle 10,000; human 7e5, the empirical EIG98
    of European-ancestry LD; Supplementary Note S15).

Outputs (in --out_dir):
  table3_finemap.csv            Table 3: four populations x (+-10, +-100 kb);
                                eta*(X), ceiling, idealized min PVE
                                (N = 1e5, h^2 = 0.3), all [common], q_min
  tableS9_idealized.csv         eta*(X) with 95% CI, ceiling, and required
                                PVE (%; Equation 15) at N in {1e4, 1e5, 1e6}
                                and h^2 in {0.1, 0.3, 0.5}: main runs, all
                                MAF classes and X

Usage (from inside figures-tables/; on Windows set PYTHONIOENCODING=utf-8):
    python compute_table3_finemap.py \
        --data_dir ../fine-mapping/results/figure_data \
        --out_dir tables
"""

import argparse
import os

import numpy as np
import pandas as pd

DEFAULT_DATA = '../fine-mapping/results/figure_data'
ME = {'Duroc': 4000, 'Holstein bulls': 10000, 'Holstein cows': 10000,
      'Human EUR': 700_000}
H2S = [0.1, 0.3, 0.5]
NS = [10_000, 100_000, 1_000_000]
MAIN_ORDER = ['Duroc', 'Holstein bulls', 'Holstein cows', 'Human EUR']
MAF_ORDER = ['all', '0.01-0.05', '0.05-0.10', '0.10-0.20', '0.20-0.50']
ND = 'n.d.'


def sig3(x):
    """Three significant figures, as text (n.d. for undefined)."""
    if pd.isna(x) or not np.isfinite(x):
        return ND
    if x == 0:
        return '0'
    e = int(np.floor(np.log10(abs(x))))
    d = max(0, 2 - e)
    return f'{round(x, 2 - e):.{d}f}'


def load(d):
    ls = pd.read_csv(os.path.join(d, 'lambda_star.csv'))
    ls = ls[ls['run'] == 'main'].copy()
    ls['ceiling_new'] = 1.0 - ls['ceiling']
    ls['defined'] = np.isfinite(ls['lambda_star']) & (ls['ceiling_new'] >= 0.5)
    bad = ls[np.isfinite(ls['lambda_star']) != (ls['ceiling_new'] >= 0.5)]
    if len(bad):
        print('WARNING: eta* finite/inf disagrees with ceiling >= 0.5:')
        print(bad.to_string())
    ls.loc[~ls['defined'], ['lambda_star', 'ci_lo', 'ci_hi']] = np.nan
    ls['window'] = ls['window'].str.replace('±', '+-', regex=False)
    ls['Me'] = ls['population'].map(ME)
    ls['pop_order'] = ls['population'].map(MAIN_ORDER.index)
    ls['maf_order'] = ls['maf_class'].map(MAF_ORDER.index)
    return ls.sort_values(['pop_order', 'maf_order', 'window_kb'])


def main():
    ap = argparse.ArgumentParser(description='Table 3 and Supplementary '
                                 'Table 9 (fine-mapping resolution).')
    ap.add_argument('--data_dir', default=DEFAULT_DATA,
                    help='revision figure_data folder (default: %(default)s)')
    ap.add_argument('--out_dir', default='tables')
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    ls = load(args.data_dir)
    ds = pd.read_csv(os.path.join(args.data_dir, 'datasets.csv'))
    n_ref = dict(zip(ds['population'], ds['n_unrelated_parts_A_C']))
    ls['n'] = ls['population'].map(n_ref)

    def eta_txt(x):
        return ND if pd.isna(x) else f'{x:.1f}'

    # ---- Supplementary Table 9: eta*, ceiling, and required PVE -----------
    s9 = pd.DataFrame({
        'population': ls['population'],
        'individuals': ls['n'],
        'maf_class': ls['maf_class'],
        'X_kb': ls['window_kb'],
        'eta_star': ls['lambda_star'].map(eta_txt),
        'eta_star_ci_lo': ls['ci_lo'].map(eta_txt),
        'eta_star_ci_hi': ls['ci_hi'].map(eta_txt),
        'ceiling': ls['ceiling_new'].map(lambda x: f'{x:.3f}'),
    })
    for h2 in H2S:
        for N in NS:
            v = 100 * ls['lambda_star'] * (1 - h2) / N
            s9[f'required_pve_h2_{h2}_N{N}_pct'] = v.map(sig3)
    s9.to_csv(os.path.join(args.out_dir, 'tableS9_idealized.csv'),
              index=False)

    # ---- Table 3: main populations, +-10 and +-100 kb ---------------------
    h2, N = 0.3, 100_000
    rows = []
    for pop in MAIN_ORDER:
        for w in [10, 100]:
            sel = ls[(ls.population == pop) & (ls.window_kb == w)]
            a = sel[sel.maf_class == 'all'].iloc[0]
            c = sel[sel.maf_class == '0.20-0.50'].iloc[0]
            me = ME[pop]
            rows.append({
                'Population': pop,
                'n': int(a['n']),
                'Window': f'+-{w} kb',
                'eta_star_all': sig3(a['lambda_star']),
                'eta_star_common': sig3(c['lambda_star']),
                'ceiling_all': f"{a['ceiling_new']:.2f}",
                'ceiling_common': f"{c['ceiling_new']:.2f}",
                'pve_idealized_all_pct':
                    sig3(100 * a['lambda_star'] * (1 - h2) / N),
                'pve_idealized_common_pct':
                    sig3(100 * c['lambda_star'] * (1 - h2) / N),
                'Me': me,
                'q_min_pct': sig3(100 * 30 * h2 / me),
            })
    t3 = pd.DataFrame(rows)
    t3.to_csv(os.path.join(args.out_dir, 'table3_finemap.csv'), index=False)
    print(t3.to_string(index=False))


if __name__ == '__main__':
    main()
