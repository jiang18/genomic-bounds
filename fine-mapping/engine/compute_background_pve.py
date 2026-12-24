"""Background PVE: rbar2_i = [1 + sum_{l != i}(r2adj_il - f)] / M_chr (Section S17.4); nothing is set to zero.
Run from fine-mapping/ after exact_ld_scores.py. Outputs (results/background_pve/): rbar2_per_variant.csv.gz, rbar2_summary.csv,
step1_check.csv (sampled scores vs scores with every variant), step2_baseline_by_maf.csv (baseline f by MAF class).
loco_requirement.py then computes the LOCO effect-size requirement."""
import sys
sys.dont_write_bytecode = True; sys.path.insert(0, 'engine')
import numpy as np, pandas as pd
from summary_utils import wq, wshare, GROUPS
R = 'results'; O = 'results/background_pve'
POPS = [('Duroc', 'DUR'), ('Holstein bulls', 'HOLbull'), ('Holstein cows', 'HOLcow'), ('Human EUR', 'EUR')]
SEL = [None, 0, 1, 2, 3]
pv, summ, chk, ft = ([] for _ in range(4))
for pop, key in POPS:
    z = np.load(f'{R}/loco/ldfar/{key}.npz'); a = np.load(f'{R}/idealized/{key}.npz'); x = np.load(f'{O}/work_{key}.npz')
    assert (z['pos'] == a['pos']).all() and (z['chr'] == a['chr']).all() and (z['cls'] == a['cls']).all()
    cls, w, n, ch = a['cls'], a['class_share'], int(z['n']), z['chr']; f = float(z['inter_r2adj'].mean())
    mc = z['m_chr']; M = mc.sum(); Mc = mc[ch - 1].astype(float); assert (mc == x['m']).all() and n == int(x['n'])
    # Step 1
    near = z['l_adj_2Mb'] - f * (z['m_2Mb'] - 1); Mb, mb = z['M'][:, 1:], z['mean'][:, 1:]; assert (z['m_2Mb'] + Mb.sum(1) == Mc).all() and np.isfinite(mb).all()
    far = (Mb * (mb - f)).sum(1); rb, rb2 = (near + far) / Mc, near / Mc
    # exact: every variant on the chromosome
    S, m = x['S'], x['m'].astype(float); adj = lambda s, k: s - (k - s) / (n - 2); own = S[np.arange(50000), ch - 1]
    ex = (1 + adj(own - 1, Mc - 1) - f * (Mc - 1)) / Mc
    s4 = x['sel']; Dn, Df, mn = x['direct'].T; assert np.allclose(Dn + Df + 1, own[s4], rtol=1e-4) and (mn == z['m_2Mb'][s4] - 1).all()
    e4 = (1 + adj(Dn, mn) - f * mn + adj(Df, Mc[s4] - 1 - mn) - f * (Mc[s4] - 1 - mn)) / Mc[s4]; e42 = (1 + adj(Dn, mn) - f * mn) / Mc[s4]
    for lab, new, ref, c in [('400, whole chromosome', rb[s4], e4, cls[s4]), ('400, within 2 Mb', rb2[s4], e42, cls[s4]), ('all 50,000, whole chromosome', rb, ex, cls)]:
        u, v = wq(new, c, w, .5), wq(ref, c, w, .5)
        chk.append(dict(population=pop, comparison=lab, median_estimate=u, median_every_variant=v, diff_pct=100 * (u / v - 1), correlation=np.corrcoef(new, ref)[0, 1], share_le0_estimate=wshare(new <= 0, c, w), share_le0_every_variant=wshare(ref <= 0, c, w)))
    # Step 2: exact mean r2adj of each class with every variant on the other chromosomes; SE deletes one chromosome at a time (from both sides)
    nc = len(m); A = adj(S, m); A[np.arange(50000), ch - 1] = 0
    T = np.array([[A[(cls == k) & (ch == c + 1)].sum(0) for c in range(nc)] for k in range(4)]); cnt = np.array([[((cls == k) & (ch == c + 1)).sum() for c in range(nc)] for k in range(4)])
    N = cnt[:, :, None] * m[None, None] * (1 - np.eye(nc))[None]
    def fk(keep): g = np.ix_(range(4), keep, keep); v = T[g].sum((1, 2)) / N[g].sum((1, 2)); return np.r_[w @ v, v]
    F = fk(np.arange(nc)); J = np.array([fk(np.delete(np.arange(nc), c)) for c in range(nc)]); se = np.sqrt((nc - 1) / nc * ((J - J.mean(0)) ** 2).sum(0))
    fstored_se = z['inter_r2adj'].std(ddof=1) / np.sqrt(len(z['inter_r2adj'])); rc = rb - (F[1:][cls] - f) * (Mc - 1) / Mc; ra = rb - (F[0] - f) * (Mc - 1) / Mc; rcx = ex - (F[1:][cls] - f) * (Mc - 1) / Mc
    for j, (g, s) in enumerate(zip(GROUPS, SEL)):
        b, d, e = (wq(v, cls, w, .5, s) for v in (rb, rc, ra))
        ft.append(dict(population=pop, maf_class=g, f_stored=f, f_stored_se=fstored_se, f_exact=F[j], f_exact_se=se[j], f_exact_over_stored=F[j] / f, median_rbar2=b, median_rbar2_class_f=d, change_pct=100 * (d / b - 1),
                       median_rbar2_exact_common_f=e, change_common_f_pct=100 * (e / b - 1), share_le0=wshare(rb <= 0, cls, w, s), share_le0_class_f=wshare(rc <= 0, cls, w, s), share_le0_every_variant_class_f=wshare(rcx <= 0, cls, w, s)))
        r = dict(population=pop, maf_class=g, n_variants=int(50000 if s is None else (cls == s).sum()))
        for nm, v in (('rbar2', rb), ('rbar2_2mb', rb2)):
            r.update({f'{nm}_median': wq(v, cls, w, .5, s), f'{nm}_p10': wq(v, cls, w, .1, s), f'{nm}_p90': wq(v, cls, w, .9, s), f'{nm}_mean': float(v[cls == s].mean() if s is not None else sum(w[k] * v[cls == k].mean() for k in range(4)))})
        r['share_rbar2_le0'] = wshare(rb <= 0, cls, w, s); r['share_rbar2_2mb_le0'] = wshare(rb2 <= 0, cls, w, s); summ.append(r)
    pv.append(pd.DataFrame(dict(population=pop, chr=ch, pos=z['pos'], maf=a['maf'], maf_class=np.array(GROUPS[1:])[cls], class_weight=w[cls], M_chr=Mc.astype(int), rbar2=rb, rbar2_2mb=rb2)))
D = lambda v: pd.DataFrame(v)
pd.concat(pv).to_csv(f'{O}/rbar2_per_variant.csv.gz', index=False, float_format='%.6g')
for v, nm in [(summ, 'rbar2_summary'), (chk, 'step1_check'), (ft, 'step2_baseline_by_maf')]:
    D(v).to_csv(f'{O}/{nm}.csv', index=False, float_format='%.5g', na_rep='NA')
pd.set_option('display.width', 260, 'display.max_columns', 40)
p = lambda t: print(t.to_string(index=False, float_format=lambda v: f'{v:.4g}'), '\n')
p(D(chk)); p(D(ft)); p(D(summ))
