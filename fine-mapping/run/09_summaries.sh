#!/bin/bash
# Summaries of the simulations, and the background PVE (Sections S12.2 and S17). Run after 08_fullgrm.sh.
cd "$(dirname "$0")/.."
R=results
mkdir -p $R/ldscore $R/fullgrm/crossterm $R/background_pve
set -e
python3 engine/summarize_loco.py
python3 engine/summarize_ldscore_windows.py --out $R/ldscore/ldscore_causal \
  "Duroc|191|$R/loco/ldw/DUR.npz|$R/idealized/DUR.npz" "Holstein bulls|247|$R/loco/ldw/HOLbull.npz|$R/idealized/HOLbull.npz" \
  "Holstein cows|1257|$R/loco/ldw/HOLcow.npz|$R/idealized/HOLcow.npz" "Human EUR|525|$R/loco/ldw/EUR.npz|$R/idealized/EUR.npz" \
  "cows_n191_d1|191|$R/sample_size/ldw/HOLcow_n191.npz|$R/sample_size/HOLcow_n191.npz" \
  "cows_n247_d1|247|$R/sample_size/ldw/HOLcow_n247.npz|$R/sample_size/HOLcow_n247.npz" \
  "cows_n525_d1|525|$R/sample_size/ldw/HOLcow_n525.npz|$R/sample_size/HOLcow_n525.npz" \
  "bulls_n191_d1|191|$R/equal_size/ldw/HOLbull_n191.npz|$R/equal_size/HOLbull_n191.npz" \
  "eur_n191_d1|191|$R/equal_size/ldw/EUR_n191.npz|$R/equal_size/EUR_n191.npz"
python3 engine/compare_fullgrm_idealized.py
python3 engine/export_tables.py
python3 engine/exact_ld_scores.py
OPENBLAS_NUM_THREADS=1 python3 engine/compute_background_pve.py
python3 engine/loco_requirement.py
# Pairs of variants: run check_fullgrm_pairs.py for each sample (usage in the script), then summarize_fullgrm_pairs.py
