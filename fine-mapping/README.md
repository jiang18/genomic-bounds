# Fine-mapping resolution from whole-genome sequence LD

Scripts and archived results for the fine-mapping analyses (main text Sections 2.6, 3.5, and 4.5; Supplementary Note Sections S11-S18): Figure 6, Table 3, Supplementary Figure 3, and Supplementary Tables 9-12.

**Notation.** The code and the column names were written before the notation of the paper was final. `lambda` in the code is the NCP $\eta$ in the paper (so `lambda_star` is $\eta^*(X)$), and `k*` or `kstar` is $\kappa^*(X)$.

## Layout

| Folder | Contents |
|---|---|
| `engine/` | Python and shell scripts |
| `run/` | Run scripts, numbered in running order, with all seeds and settings |
| `results/figure_data/` | Results of the simulations (CSV); see the README there |
| `results/background_pve/` | Background PVE per variant, and the LOCO effect-size requirement |

## Scripts

| Analysis | Section | Scripts in `engine/` | Run by |
|---|---|---|---|
| Relatedness pruning (KING) | S16 | `prune_relatives.sh` | |
| Variant sets and sampling of causal variants | S16, S17.1 | `select_causal_variants.py` | `01_variant_sets.sh`, then the script |
| Idealized bound | S17.1 | `simulate_idealized.py`, `summarize_idealized.py` | `02_idealized.sh` |
| LOCO limit | S17.3 | `simulate_loco_limit.py`, `summarize_loco.py` | `03_loco.sh` |
| Checks: sample size, candidate region, imputation | S18 | `check_distant_proxies.py`, `check_imputation.py`, `summarize_checks.py` | `04`-`06` |
| Full-GRM analysis | S17.2 | `select_grm_markers.py`, `check_fullgrm_genotypes.py`, `simulate_fullgrm.py`, `summarize_fullgrm.py`, `compare_fullgrm_idealized.py` | `07`-`08` |
| Full-GRM approximation for pairs of variants | S12.2 | `check_fullgrm_pairs.py`, `summarize_fullgrm_pairs.py` | |
| Background PVE | S17.4 | `ldscore_windows.py`, `ldscore_far.py`, `exact_ld_scores.py`, `compute_background_pve.py` | `03`, `09` |
| LOCO effect-size requirement | S14.1, S15 | `loco_requirement.py` | `09_summaries.sh` |
| Expected share of significant SNPs under LOCO | S3.3, S14.1 | `predict_loco_inflation.py` | |

`finemap_sim.py` is the simulation engine, `summary_utils.py` and `finemap_summary.py` hold shared functions, and `export_tables.py` and `summarize_ldscore_windows.py` write additional tables.

## Running

Run the Python scripts from this folder (`fine-mapping/`); the scripts in `run/` change to it themselves. They need PLINK 2 and Python 3 with NumPy, pandas, SciPy, and threadpoolctl, and most were run with 50-100 processes.

The genotype files are not archived here because of their size; the sources and quality control are given in Section S16. The run scripts expect one PLINK file set per chromosome for each population, at the paths shown in `run/01_variant_sets.sh` and `run/07_fullgrm_genotypes.sh`. Per-variant simulation output (`.npz`) is not archived either.

Two scripts need only the archived results: `loco_requirement.py` and `predict_loco_inflation.py`. The figures and tables can also be regenerated from the archived results without any genotype data; see `../figures-tables/README.md`.
