"""
compute_table2_thresholds.py
----------------------------
Generates Table 2 of the manuscript: detection thresholds for livestock and
human GWAS. Fine-mapping thresholds are reported by population in Table 3
(compute_table3_finemap.py), from whole-genome sequence LD.

The output is *transposed* relative to a row-per-species layout: parameters
are rows and species are columns, so the table reads vertically by species.

All values are computed from closed-form formulas (no external data needed).
Species parameters follow Supplementary Note S15:
    Cattle  (Ne=100,    L=25 Morgans, Me=10,000)
    Pig     (Ne=50,     L=20 Morgans, Me= 4,000)
    Chicken (Ne=50,     L=30 Morgans, Me= 6,000)
    Human   (Ne=5,000,  L=35 Morgans, Me=700,000; Ne is the value for which
             4NeL matches the empirical EIG98 of European-ancestry LD, S15)

Output:
    tables/table2_thresholds.csv

Usage:
    python compute_table2_thresholds.py [--out_dir tables]
"""

import argparse
import os
import pandas as pd

# ---------------------------------------------------------------------------
# Species parameters (Supplementary Note S15)
# ---------------------------------------------------------------------------
SPECIES = [
    {'name': 'Cattle',  'Ne': 100,   'L': 25},
    {'name': 'Pig',     'Ne': 50,    'L': 20},
    {'name': 'Chicken', 'Ne': 50,    'L': 30},
    {'name': 'Human',   'Ne': 5000,  'L': 35},
]

H2_VALUES = [0.1, 0.3, 0.5]

# Proximal-contamination mass fraction (>0.998 for all simulated populations)
RHO = 1.0


# ---------------------------------------------------------------------------
# Formulas
# ---------------------------------------------------------------------------
def meff(Ne, L):
    return 4 * Ne * L


def q_min(h2, Me):
    return 30.0 * h2 / Me


def N_A_star(Me, h2, rho):
    return Me * (1.0 - h2) / (h2 * rho)


# ---------------------------------------------------------------------------
# Pretty formatters
# ---------------------------------------------------------------------------
def fmt_int(x):
    return f'{int(round(x)):,}'


def fmt_pct(x):
    """Percentage value with at most two significant digits (half up)."""
    from decimal import Decimal, ROUND_HALF_UP
    d = Decimal(repr(round(x, 10)))
    q = Decimal(1).scaleb(d.adjusted() - 1)
    return format(d.quantize(q, rounding=ROUND_HALF_UP).normalize(), 'f')


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main(out_dir):
    os.makedirs(out_dir, exist_ok=True)

    # Compute everything we need per species
    rows_data = {}
    for sp in SPECIES:
        Ne, L = sp['Ne'], sp['L']
        Me = meff(Ne, L)
        d = {
            'Ne':       Ne,
            'L':        L,
            'Me':    Me,
        }
        for h2 in H2_VALUES:
            d[f'q_h2_{h2}']  = q_min(h2, Me) * 100.0          # %
            d[f'NA_h2_{h2}'] = N_A_star(Me, h2, RHO)
        rows_data[sp['name']] = d

    # ------------------------------------------------------------------
    # Build the transposed table (rows = parameters, cols = species)
    # ------------------------------------------------------------------
    species_names = [sp['name'] for sp in SPECIES]

    table_rows = []

    def add_row(label, values, fmt=str):
        row = {'Parameter': label}
        for sp_name, val in zip(species_names, values):
            row[sp_name] = fmt(val) if fmt else val
        table_rows.append(row)

    # Demographics
    add_row('Ne',
            [rows_data[s]['Ne'] for s in species_names], fmt_int)
    add_row('L (Morgans)',
            [rows_data[s]['L'] for s in species_names], fmt_int)
    add_row('Me',
            [rows_data[s]['Me'] for s in species_names], fmt_int)

    # Detection thresholds q_min (%)
    for h2 in H2_VALUES:
        add_row(f'q_min (%) at h2={h2}',
                [rows_data[s][f'q_h2_{h2}'] for s in species_names], fmt_pct)

    # Transition scale N_A*
    for h2 in H2_VALUES:
        add_row(f'N_A* at h2={h2}',
                [rows_data[s][f'NA_h2_{h2}'] for s in species_names], fmt_int)

    df = pd.DataFrame(table_rows)

    # Save
    out_path = os.path.join(out_dir, 'table2_thresholds.csv')
    df.to_csv(out_path, index=False)

    print('\n=== Table 2: Detection Thresholds (transposed) ===\n')
    print(df.to_string(index=False))
    print(f'Saved: {out_path}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description='Compute Table 2: detection thresholds.')
    parser.add_argument(
        '--out_dir', default='tables',
        help='Output directory for CSV files (default: tables)')
    args = parser.parse_args()
    main(args.out_dir)
