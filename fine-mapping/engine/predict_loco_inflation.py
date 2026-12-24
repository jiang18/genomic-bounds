"""Predicted LOCO inflation from per-variant rbar2 (Sections 5.4, S3.3, and S14.1).
chi2_l = (1 + NCP_l) * chi2_1, NCP_l = c_LOCO * N * h2_chr * rbar2_l, h2_chr = h2 * M_chr / M (background only, no large effects).
lambda_GC, mean chi2 and the share of significant SNPs use the per-variant values; no distribution is fitted.
Run from fine-mapping/: python engine/predict_loco_inflation.py"""
import numpy as np, pandas as pd
from scipy.stats import chi2, gamma
from scipy.optimize import brentq
d = pd.read_csv('results/background_pve/rbar2_per_variant.csv.gz', dtype={'chr': str})
Z = chi2.ppf((np.arange(400) + .5) / 400, 1); ME = 684893
def wq(x, w, p):
    o = np.argsort(x); c = np.cumsum(w[o]); return x[o][np.searchsorted(c, p * c[-1])]
def SN(N, h2):  # Marchenko-Pastur S(N)/N for N < M_e (Section S10.7)
    g = N / ME; lo, hi = (1 - g**.5)**2, (1 + g**.5)**2; t = np.linspace(lo, hi, 100001)[1:-1]; f = np.sqrt((hi - t) * (t - lo)) / t
    return np.trapezoid(f * t * h2 / (t * h2 + 1 - h2), t) / np.trapezoid(f, t)
def run(pop, N, h2, c, p, mafmin=0):
    a = d[d.population == pop]; M = a.drop_duplicates('chr').M_chr.sum(); a = a[a.maf >= mafmin]; w = a.class_weight.to_numpy()
    n = np.clip(c * N * h2 * a.rbar2.to_numpy() * a.M_chr.to_numpy() / M, 0, None)
    x = ((1 + n)[:, None] * Z).ravel(); W = np.repeat(w, Z.size)
    return wq(n, w, .5), wq(x, W, .5) / chi2.median(1), np.average(1 + n, weights=w), np.average(chi2.sf(chi2.isf(p, 1) / (1 + n), 1), weights=w)
def share_from_median_mean(m, M, p=5e-8):  # Section S3.3: gamma distribution of NCP_l with median m and mean M
    k = brentq(lambda k: gamma.ppf(.5, k) / k - m / M, .05, 1000); n = gamma.ppf((np.arange(4000) + .5) / 4000, k, scale=M / k)
    return chi2.sf(chi2.isf(p, 1) / (1 + n), 1).mean()
if __name__ == '__main__':
    print('median and mean rbar2:'); 
    for k, a in d.groupby('population'): print('  %-15s median %.6f mean %.6f' % (k, wq(a.rbar2.to_numpy(), a.class_weight.to_numpy(), .5), np.average(a.rbar2, weights=a.class_weight)))
    print('Dairy LOCO GWAS, N = 294,079, P < 1e-7, h2 = 0.3: median NCP, lambda_GC, mean chi2, share significant')
    for pop in ('Holstein cows', 'Holstein bulls'):
        for mm in (0, .05):
            for c in (1., 1 / .7): print('  %-15s MAF>=%.2f c=%.2f: %.1f  %.1f  %.1f  %.3f' % ((pop, mm, c) + run(pop, 294079, .3, c, 1e-7, mm)))
    print('UK Biobank: c, median NCP, lambda_GC, mean chi2')
    for nm, N, hs in (('BMI', 403610, (.25, .3)), ('height', 404900, (.45, .5, .55)), ('BMI', 459000, (.25, .3)), ('height', 459000, (.5, .55, .6))):
        for h in hs:
            c = (1 - SN(N, h)) / (1 - h); r = run('Human EUR', N, h, c, 5e-8); print('  %-7s N=%d h2=%.2f c=%.2f: %.2f  %.2f  %.2f' % (nm, N, h, c, r[0], r[1], r[2]))
    print('Share significant at p < 5e-8, exact (each variant its own NCP) vs one NCP for all (Section S3.3)')
    T = chi2.isf(5e-8, 1); f = lambda n: chi2.sf(T / (1 + n), 1)
    for k, a in d.groupby('population'):
        w = a.class_weight.to_numpy(); r = np.clip(a.rbar2.to_numpy() * a.M_chr.to_numpy(), 0, None)
        print('  %-15s median NCP 30: %.3f   mean NCP 30: %.3f   shortcut f(30): %.3f' % (k, np.average(f(r * 30 / wq(r, w, .5)), weights=w), np.average(f(r * 30 / np.average(r, weights=w)), weights=w), f(30)))
        q = wq(a.rbar2.to_numpy(), w, .5), np.average(a.rbar2, weights=w)
        print('  %-15s Section S14.1: median NCP 30, gamma from the median and mean rbar2: %.3f' % (k, share_from_median_mean(30, 30 * q[1] / q[0])))
        e = max(abs(share_from_median_mean(x, x * q[1] / q[0]) - np.average(f(r * x / wq(r, w, .5)), weights=w)) for x in (1, 1.5, 2, 3, 5, 7, 10, 15, 20, 30, 40, 50))
        print('  %-15s Section S14.1: largest error of the approximation, median NCP 1-50: %.3f' % (k, e))
