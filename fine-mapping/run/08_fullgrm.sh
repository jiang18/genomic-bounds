#!/bin/bash
# Full-GRM simulation (Section S17.2): 50,000 causal variants per sample, h2 = 0.1-0.9, and the idealized model in the same sample, with the
# same random draws. It first checks that the engine reproduces finemap_sim.py exactly. Run after 07_fullgrm_genotypes.sh.
cd "$(dirname "$0")/.."
R=results; D=$R/fullgrm
mkdir -p $R/logs
echo "START validate $(date '+%m-%d %H:%M')"
python3 engine/simulate_fullgrm.py --validate-engine --bed-pattern "$D/bed/DUR_chr{c}" --validate-chr 18 --validate-n 40 \
  > $R/logs/fullgrm_validate.log 2>&1 && grep -q "max |P_mine - P_finemap_sim| = 0$" $R/logs/fullgrm_validate.log \
  && echo "DONE validate (bit-exact)" || { echo "FAIL validate"; exit 1; }
run() { local s=$1 chr=$2 seed=$3
  [ -s $D/npz/${s}_pairs.npz ] && { echo "SKIP $s"; return; }
  echo "START $s $(date '+%m-%d %H:%M')"
  python3 engine/simulate_fullgrm.py --sample $s --bed-pattern "$D/bed/${s}_chr{c}" --chroms $chr --causal-npz $R/idealized/$s.npz \
    --grm-prefix $D/grm/$s --out-dir $D/npz --procs 100 --seed $seed > $R/logs/fullgrm_$s.log 2>&1 \
    && echo "DONE $s $(date '+%m-%d %H:%M')" || echo "FAIL $s"; }
run DUR 1-18 2026111401
run HOLbull 1-29 2026111402
run HOLcow 1-29 2026111403
python3 engine/summarize_fullgrm.py > $R/logs/fullgrm_summary.log 2>&1 && echo "DONE summary" || echo "FAIL summary"
echo "all done"
