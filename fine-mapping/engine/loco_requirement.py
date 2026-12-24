"""LOCO effect-size requirement and the N at which the background alone gives a LOCO NCP of 30 (Sections S14.1 and S17.4).

Uses only archived results: the background PVE per variant (rbar2_per_variant.csv.gz) and kappa*(X) (loco_kappa_star.csv).
  q_bg,i / h2 = rbar2_i * M_chr / M      requirement = kappa*(X) * median q_bg      q_min = 30 h2 / M_e
Run from fine-mapping/: python engine/loco_requirement.py
Outputs (results/background_pve/): loco_threshold.csv, loco_nbg.csv
"""
import numpy as np
import pandas as pd

H2 = 0.3
ME = {'Duroc': 4000, 'Holstein bulls': 10000, 'Holstein cows': 10000, 'Human EUR': 700000}
OUT = 'results/background_pve'


def weighted_quantile(x, w, p):
    o = np.argsort(x, kind='stable')
    c = np.cumsum(w[o])
    return x[o][min(np.searchsorted(c, p * c[-1]), len(x) - 1)]


pv = pd.read_csv(f'{OUT}/rbar2_per_variant.csv.gz', dtype={'chr': str})
kap = pd.read_csv('results/figure_data/loco_kappa_star.csv', dtype={'M_bg': str})
kap = kap[kap.maf_class == 'all']
req, nbg = [], []
for pop, me in ME.items():
    d = pv[pv.population == pop]
    # class_weight is the weight of a MAF class; its variants share it equally
    w = (d.class_weight / d.groupby('maf_class').pos.transform('size')).to_numpy()
    m_chr = d.M_chr.to_numpy(float)
    m_tot = d.drop_duplicates('chr').M_chr.sum()
    q = d.rbar2.to_numpy() * m_chr / m_tot          # q_bg / h2
    med, q_min = weighted_quantile(q, w, 0.5), 30 / me
    share = lambda keep: float(w[keep].sum() / w.sum())
    for r in kap[kap.population == pop].itertuples():
        ok = np.isfinite(r.kappa_star)
        req.append({'population': pop, 'M_bg': r.M_bg, 'window': r.window, 'kappa_star': r.kappa_star, 'kappa_star_ci_lo': r.ci_lo,
                    'kappa_star_ci_hi': r.ci_hi, 'ceiling': f'{r.ceiling:.6f}', 'qbg_pct_h2_0.3_median': 100 * H2 * med,
                    'loco_threshold_pct_h2_0.3': 100 * H2 * r.kappa_star * med if ok else np.nan, 'q_min_pct_h2_0.3': 100 * H2 * q_min,
                    'threshold_over_q_min': r.kappa_star * med / q_min if ok else np.nan,
                    'share_with_loco_window': share(r.kappa_star * q < q_min) if ok else 0.0})
    for h2 in (0.1, 0.3, 0.5):                      # c_LOCO at its large-N value, 1 / (1 - h2_LOCO)
        pos = q > 0
        n30 = np.where(pos, 30 * (1 - h2 * (1 - m_chr / m_tot)) / (h2 * np.where(pos, q, 1)), np.inf)
        nbg.append({'population': pop, 'h2': h2, **{f'N_bg_p{p}': weighted_quantile(n30, w, p / 100) for p in (10, 50, 90)}})
for name, rows in (('loco_threshold', req), ('loco_nbg', nbg)):
    t = pd.DataFrame(rows)
    t.to_csv(f'{OUT}/{name}.csv', index=False, float_format='%.5g', na_rep='NA')
    print(t.to_string(index=False), '\n')
