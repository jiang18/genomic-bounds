# Results of the fine-mapping simulations

Tidy CSV files. The methods are in the Supplementary Note (Sections S12.2 and S16-S18), and the seeds are in the run scripts (`../../run/`).

**Conventions**

- `eta` is the NCP $\eta$, `eta_star` is $\eta^{\ast}(X)$, and `kappa_star` is $\kappa^{\ast}(X)$.
- `ceiling` is the share of causal variants localized at a very large effect size ($\eta = 10^4$, or $\kappa = 10^4$ under LOCO).
- `eta_star` and `kappa_star` are `inf` (`NA` in the full-GRM files) when not defined (more than half of the causal variants cannot be localized).
- `maf_class`: `all` weights the four MAF classes by their genome-wide shares.
- `window`: `itself` is $X = 0$ (the causal variant itself), and `±10 kb` is $X = 10$ kb. A causal variant is localized when its expected posterior probability within the window is at least 0.9.
- Confidence intervals (`ci_lo`, `ci_hi`): 95%, from 200 bootstrap resamples of causal variants.
- `run`: `main` (unrelated samples), `cows_n191_d1`, `cows_n247_d1`, `cows_n525_d1`, `bulls_n191_d1`, `eur_n191_d1` (subsets of the sample), `pm2mb` (candidate region of ±2 Mb), and `pm1mb_same` (±1 Mb, with the same causal variants as `pm2mb`).

| File | Contents | Section |
|---|---|---|
| `datasets.csv`, `qc_summary.csv`, `run_info.csv` | Data sources, variant counts after quality control, and run information | S16 |
| `eta_star.csv`, `localized_curves.csv` | Requirement under the idealized bound, and share localized against the NCP | S17.1, S18 |
| `share_at_reference_eta.csv` | Share localized and mean posterior probability at seven NCP values | S17.1 |
| `fullgrm_eta_star.csv`, `fullgrm_curves.csv` | The same for the full-GRM analysis (`statistic = full`) and the idealized model in the same sample (`ideal_insample`) | S17.2 |
| `fullgrm_vs_removed.csv` | Full-GRM requirement relative to the idealized one, and the bracket of Equation 16 (`pred_lower`, `pred_upper`) | S17.2 |
| `fullgrm_runs.csv`, `fullgrm_comparisons.csv`, `fullgrm_pair_ratio.csv`, `grm_eigenvalues.csv` | Run information, comparisons between models, LD of the full-GRM statistics, and GRM eigenvalues | S17.2 |
| `fullgrm_contrast_pairs.csv` | Check of the full-GRM approximation for pairs of variants | S12.2 |
| `loco_kappa_star.csv`, `loco_curves.csv` | LOCO requirement, and share localized against $\kappa$ | S17.3 |
| `loco_ldscore_profile.csv`, `loco_diagnostics.csv` | LD scores by distance, and checks of the sampled LD scores | S17.4 |
| `refsize_summary.csv`, `equaln_summary.csv` | Sample size and equal sample size | S18.1, S18.2 |
| `proxy_summary.csv`, `proxy_counts.csv`, `imputation_check.csv` | Near-identical proxies, and the imputation check | S18.3, S18.4 |
| `ldscore_by_window.csv` | Windowed LD scores | S18.5 |

The background PVE is in `../background_pve/`.
