"""
compute_tableS10_fullgrm.py
---------------------------
Supplementary Table 10: full-GRM fine-mapping analysis (samples
including relatives, GRM from an emulated 50K SNP panel).

Inputs (--data_dir, default ../fine-mapping/results/figure_data):
  fullgrm_vs_removed.csv   required N beta^2, full GRM vs the idealized model
                           with the background removed; `ratio`, `pred_lower`,
                           `cbar_eq4`
  fullgrm_eta_star.csv     eta*_full(X) (column `eta_star`) and
                           `share_eta30`, rows with statistic == 'full'
All causal variants (maf_class == 'all'); Duroc, Holstein bulls, Holstein
cows; h^2 in {0.1, 0.3, 0.5, 0.7, 0.9}; all six windows.

Columns:
  sample, individuals, h2, X_kb (0 = the causal variant itself)
  eta_star_full         eta*_full(X), in units of eta_full; n.d. when not
                        defined (share localized at 1e4 below 0.5)
  full_over_idealized
                        required N beta^2, full GRM / idealized (same sample)
  eq16_lower_over_idealized
                        lower end of the Equation 16 bracket relative to the
                        idealized requirement = `pred_lower` = 1/(1 - h^2 cbar_eq4)
  eq16_upper_over_idealized
                        upper end relative to idealized = 1/((1 - h^2) cbar_eq4)
  position_between_eq16_ends   (ratio - lower) / (upper - lower); 0 = lower end,
                        1 = upper end
  share_localized_eta_full_30, share_localized_eta_full_20
                        share of causal variants localized (E[P_X] >= 0.9)
                        at eta_full = 30 (`share_eta30`) and at 20 (interpolated)

Usage (from inside figures-tables/; on Windows set PYTHONIOENCODING=utf-8):
    python compute_tableS10_fullgrm.py \
        --data_dir ../fine-mapping/results/figure_data \
        --out tables/tableS10_fullgrm.csv
"""

import argparse
import os

import numpy as np
import pandas as pd

DEFAULT_DATA = '../fine-mapping/results/figure_data'
SAMPLES = ['Duroc', 'Holstein bulls', 'Holstein cows']
WIN_KB = {'itself': 0, '±5 kb': 5, '±10 kb': 10, '±25 kb': 25,
          '±50 kb': 50, '±100 kb': 100}
ND = 'n.d.'


def fmt(x, nd):
    return ND if pd.isna(x) else f'{x:.{nd}f}'


def main():
    ap = argparse.ArgumentParser(description='Supplementary Table 10 '
                                 '(full-GRM fine-mapping check).')
    ap.add_argument('--data_dir', default=DEFAULT_DATA,
                    help='figure_data folder (default: %(default)s)')
    ap.add_argument('--out', default='tables/tableS10_fullgrm.csv')
    args = ap.parse_args()

    vr = pd.read_csv(os.path.join(args.data_dir, 'fullgrm_vs_removed.csv'))
    vr = vr[vr.maf_class == 'all']
    fl = pd.read_csv(os.path.join(args.data_dir, 'fullgrm_eta_star.csv'))
    fl = fl[(fl.statistic == 'full') & (fl.maf_class == 'all')].copy()
    # share localized at eta_full = 20 (log-linear interpolation on the curves,
    # as for the stored share at 30)
    cv = pd.read_csv(os.path.join(args.data_dir, 'fullgrm_curves.csv'))
    cv = cv[(cv.statistic == 'full') & (cv.maf_class == 'all')].copy()
    cv['h2'] = cv['h2'].astype(float)
    s20 = (cv.sort_values('eta').groupby(['sample', 'h2', 'window'])[['eta', 'share_localized']]
           .apply(lambda g: np.interp(np.log(20.0), np.log(g['eta']),
                                      g['share_localized']))
           .rename('share_eta20').reset_index())
    fl['h2'] = fl['h2'].astype(float)
    df = vr.merge(fl[['sample', 'h2', 'window', 'eta_star', 'ceiling',
                      'share_eta30']],
                  on=['sample', 'h2', 'window'], how='left', validate='1:1')
    assert df['ceiling'].notna().all(), 'unmatched full-GRM rows'
    df = df.merge(s20, on=['sample', 'h2', 'window'], how='left', validate='1:1')

    defined = np.isfinite(df['eta_star']) & (df['ceiling'] >= 0.5)
    bad = df[df['eta_star'].notna() & np.isfinite(df['eta_star'])
             & ~defined]
    if len(bad):
        print('WARNING: finite eta*_full with ceiling below 0.5:')
        print(bad.to_string())
    df.loc[~defined, 'eta_star'] = np.nan

    lower = df['pred_lower']
    upper = 1.0 / ((1.0 - df['h2']) * df['cbar_eq4'])
    chk = 1.0 / (1.0 - df['h2'] * df['cbar_eq4'])
    if np.nanmax(np.abs(chk - lower) / lower) > 1e-3:
        print('WARNING: pred_lower differs from 1/(1 - h2 cbar_eq4)')
    pos = (df['ratio'] - lower) / (upper - lower)

    df['wk'] = df['window'].map(WIN_KB)
    df['so'] = df['sample'].map(SAMPLES.index)
    out = pd.DataFrame({
        'sample': df['sample'],
        'individuals': df['N'],
        'h2': df['h2'],
        'X_kb': df['wk'],
        'eta_star_full': df['eta_star'].map(
            lambda x: ND if pd.isna(x) else f'{x:.1f}'),
        'full_over_idealized': df['ratio'].map(lambda x: fmt(x, 3)),
        'eq16_lower_over_idealized': lower.map(lambda x: fmt(x, 3)),
        'eq16_upper_over_idealized': upper.map(lambda x: fmt(x, 3)),
        'position_between_eq16_ends': pos.map(lambda x: fmt(x, 2)),
        'share_localized_eta_full_30':
            df['share_eta30'].map(lambda x: fmt(x, 3)),
        'share_localized_eta_full_20':
            df['share_eta20'].map(lambda x: fmt(x, 3)),
        '_so': df['so'], '_wk': df['wk'],
    }).sort_values(['_so', 'h2', '_wk']).drop(columns=['_so', '_wk'])
    os.makedirs(os.path.dirname(args.out) or '.', exist_ok=True)
    out.to_csv(args.out, index=False)
    print('wrote', args.out, f'({len(out)} rows)')
    n_in = ((pos >= 0) & (pos <= 1)).sum()
    print(f'ratio within [lower, upper]: {n_in} of {pos.notna().sum()} '
          f'rows with a defined ratio; min position {np.nanmin(pos):.3f}, '
          f'max {np.nanmax(pos):.3f}')


if __name__ == '__main__':
    main()
