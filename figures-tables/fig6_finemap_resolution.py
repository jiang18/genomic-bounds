"""
fig6_finemap_resolution.py
--------------------------
Figure 6 and Supplementary Figure 3: fine-mapping resolution from
whole-genome sequence LD (revision runs of 2026-11-13/15).

  Figure 6 (--which main)
    (a) eta*(X) against X for the four main-text populations
        (all causal variants: solid line, filled circles; MAF 0.20-0.50:
        dashed line, open squares). Values of X at which eta*(X) is not
        defined (n.d.) are drawn with the same markers above a thin line
        at the top of the panel (one row per MAF group). Log y axis. The
        95% bootstrap CIs are narrower than the markers almost everywhere
        and are given in Supplementary Table 9, not drawn.
    (b) Ceiling = share of causal variants localized (E[P_X] >= 0.9) at
        eta = 1e4, same encoding. Dotted line at 0.5: eta*(X) is not
        defined below it.

  Supplementary Figure 3 (--which curves)
    Share of causal variants localized (E[P_X] >= 0.9) against eta, one
    panel per window, four main-text populations, all causal variants.
    Dotted line at 0.5.

Conventions (revision): the resolution requirement is eta*(X); the data
files still call it `lambda_star` / `lambda`. The data files' `ceiling`
column is the OLD definition (share NOT localized at 1e4), so the plotted
ceiling is 1 - `ceiling`. eta*(X) is not defined when the new ceiling is
below 0.5 (data: inf).

The former Supplementary Figures 4 (reference-size series) and 5 (windowed
LD scores) were dropped in the revision; their last versions are in
_archive/2026-12-13/.

Data: ../fine-mapping/results/figure_data/
      {lambda_star, localized_curves}.csv  (run == 'main')

Usage (from inside figures-tables/; on Windows set PYTHONIOENCODING=utf-8):
    python fig6_finemap_resolution.py --which main   --out figures/fig6_finemap_resolution.pdf
    python fig6_finemap_resolution.py --which curves --out figures/fig_supp_finemap_curves.pdf
"""

import argparse
import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.lines as mlines

import style
from style import DOUBLE_COL, DPI, clean_axes, panel_label

DEFAULT_DATA = '../fine-mapping/results/figure_data'
MAIN = ['Duroc', 'Holstein bulls', 'Holstein cows', 'Human EUR']
POP_COLORS = {
    'Duroc':          '#CC6677',   # rose
    'Holstein bulls': '#88CCEE',   # cyan
    'Holstein cows':  '#332288',   # indigo
    'Human EUR':      '#117733',   # green
}
WIN_ORDER = [0, 5, 10, 25, 50, 100]
WIN_LABELS = ['0', '5', '10', '25', '50', '100']
MAF_STYLE = {'all': ('-', 'o'), '0.20-0.50': ('--', 's')}


def load_main(d, name):
    df = pd.read_csv(os.path.join(d, name))
    return df[df['run'] == 'main'].copy()


def fig_main(d, out):
    ls = load_main(d, 'lambda_star.csv')
    ls['ceiling_new'] = 1.0 - ls['ceiling']
    ls['defined'] = np.isfinite(ls['lambda_star']) & (ls['ceiling_new'] >= 0.5)
    xpos = {w: i for i, w in enumerate(WIN_ORDER)}
    ytop = {'all': 3.1e4, '0.20-0.50': 1.75e4}   # rows for 'not defined'

    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE_COL, 0.42 * DOUBLE_COL))
    ax, bx = axes
    offs = {p: (k - 1.5) * 0.07 for k, p in enumerate(MAIN)}
    for pop in MAIN:
        for maf, (lsty, mk) in MAF_STYLE.items():
            s = ls[(ls.population == pop) & (ls.maf_class == maf)].copy()
            s['x'] = (s['window_kb'].map(xpos) + offs[pop]
                      + (0.02 if maf != 'all' else 0))
            s = s.sort_values('x')
            col = POP_COLORS[pop]
            mfc = col if maf == 'all' else 'white'
            r = s[s.defined]
            ax.plot(r['x'], r['lambda_star'], lsty, color=col, lw=1.0,
                    marker=mk, ms=3.2, mfc=mfc, mec=col, mew=0.8, zorder=3)
            nd = s[~s.defined]
            ax.plot(nd['x'], np.full(len(nd), ytop[maf]), linestyle='none',
                    marker=mk, ms=3.2, mfc=mfc, mec=col, mew=0.8,
                    zorder=3)
            bx.plot(s['x'], s['ceiling_new'], lsty, color=col, lw=1.0,
                    marker=mk, ms=3.2, mfc=mfc, mec=col, mew=0.8,
                    clip_on=False, zorder=3)
    ax.axhline(1.2e4, color='#BBBBBB', lw=0.5, zorder=1)
    ax.text(5.4, 2.3e4, 'Not defined', fontsize=6, color='#555555',
            ha='right', va='center')
    ax.set_yscale('log')
    ax.set_ylim(15, 4.5e4)
    ax.set_ylabel('Resolution requirement on NCP, $\\eta^*(X)$')
    bx.axhline(0.5, color='#777777', lw=0.7, ls=':')
    bx.set_ylim(0, 1)
    bx.set_ylabel('Ceiling (share localized at $\\eta = 10^4$)')
    for a in axes:
        a.set_xticks(range(len(WIN_ORDER)))
        a.set_xticklabels(WIN_LABELS)
        a.set_xlim(-0.45, len(WIN_ORDER) - 0.55)
        a.tick_params(axis='x', which='minor', bottom=False)
        a.set_xlabel('$X$ (kb)')
        clean_axes(a)
    bx.yaxis.set_minor_locator(plt.MultipleLocator(0.1))
    bx.tick_params(axis='y', which='minor', left=True)
    # two separate legends: colors = populations, line and marker = MAF group
    pops = [mlines.Line2D([], [], color=POP_COLORS[p], lw=2.0, label=p)
            for p in MAIN]
    mafs = [mlines.Line2D([], [], color='#555555', ls='-', marker='o', ms=3.2,
                          lw=1.0, label='All causal variants'),
            mlines.Line2D([], [], color='#555555', ls='--', marker='s', ms=3.2,
                          mfc='white', lw=1.0, label='MAF 0.20–0.50')]
    leg = bx.legend(handles=pops, loc='lower right', fontsize=6,
                    bbox_to_anchor=(1.0, 0.16))
    bx.add_artist(leg)
    bx.legend(handles=mafs, loc='lower right', fontsize=6, handlelength=4.5,
              bbox_to_anchor=(1.0, 0.0))
    panel_label(ax, '(a)', x=-0.18)
    panel_label(bx, '(b)', x=-0.18)
    fig.tight_layout(w_pad=2.0)
    fig.savefig(out, dpi=DPI)
    print('wrote', out)


def fig_curves(d, out):
    cv = load_main(d, 'localized_curves.csv')
    cv = cv[cv.maf_class == 'all']
    fig, axes = plt.subplots(2, 3, figsize=(DOUBLE_COL, 0.62 * DOUBLE_COL),
                             sharex=True, sharey=True)
    for k, w in enumerate(WIN_ORDER):
        a = axes.flat[k]
        for pop in MAIN:
            s = cv[(cv.population == pop) & (cv.window_kb == w)]
            s = s.sort_values('lambda')
            a.plot(s['lambda'], s['share_localized'], color=POP_COLORS[pop],
                   lw=1.0, label=pop)
        a.axhline(0.5, color='#777777', lw=0.6, ls=':')
        a.set_xscale('log')
        a.set_xlim(10, 1e4)   # no variant is localized below eta of about 20
        a.set_ylim(0, 1)
        a.set_title(f'$X$ = {w} kb' if w else '$X$ = 0')
        panel_label(a, f'({"abcdef"[k]})', x=-0.16, y=1.12)
        clean_axes(a)
        if k % 3 == 0:
            a.set_ylabel('Share localized ($E[P_X] \\geq 0.9$)')
        if k >= 3:
            a.set_xlabel('NCP ($\\eta$)')
    axes.flat[0].legend(loc='upper left', fontsize=6, handlelength=2.0)
    fig.tight_layout()
    fig.savefig(out, dpi=DPI)
    print('wrote', out)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    ap.add_argument('--data_dir', default=DEFAULT_DATA,
                    help='revision figure_data folder (default: %(default)s)')
    ap.add_argument('--which', choices=['main', 'curves'], default='main',
                    help='main = Figure 6; curves = Supplementary Figure 3')
    ap.add_argument('--out', default='figures/fig6_finemap_resolution.pdf')
    args = ap.parse_args()
    {'main': fig_main, 'curves': fig_curves}[args.which](args.data_dir,
                                                           args.out)


if __name__ == '__main__':
    main()
