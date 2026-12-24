#!/bin/bash
# LOCO limit and LD scores (Sections S17.3 and S17.4), for the causal variants of 02_idealized.sh.
#   1. exact windowed LD scores to +-2 Mb (ldscore_windows.py)
#   2. long-range LD scores by sparse sampling, 20,000 variants per chromosome, and the baseline (ldscore_far.py)
#   3. LOCO localization as N -> infinity (simulate_loco_limit.py): 1e4 background variants (main) and 1e5 (check); background within
#      +-10 Mb in livestock and +-1 Mb in humans; two runs at a time, 50 processes each
cd "$(dirname "$0")/.."
R=results; O=$R/loco
mkdir -p $O/ldw $O/ldfar $O/sim $R/logs
declare -A CHR=([DUR]=1-18 [HOLbull]=1-29 [HOLcow]=1-29 [EUR]=1-22)
declare -A D=([DUR]=10000000 [HOLbull]=10000000 [HOLcow]=10000000 [EUR]=1000000)
declare -A X=([DUR]=1 [HOLbull]=2 [HOLcow]=3 [EUR]=4)
step() { local tag=$1 out=$2; shift 2
  [ -s $out ] && { echo "SKIP $tag"; return 0; }
  echo "START $tag $(date '+%m-%d %H:%M')"
  "$@" > $R/logs/loco_$tag.log 2>&1 && echo "DONE $tag $(date '+%m-%d %H:%M')" || { echo "FAIL $tag"; return 1; }; }
for k in DUR HOLbull HOLcow EUR; do
  step ldw_$k $O/ldw/$k.npz python3 engine/ldscore_windows.py --npz $R/idealized/$k.npz --bed-pattern "$R/variant_sets/${k}_chr{c}" \
    --chroms ${CHR[$k]} --out $O/ldw/$k.npz --procs 100 || exit 1
done
for k in DUR HOLbull HOLcow EUR; do
  step ldfar_$k $O/ldfar/$k.npz python3 engine/ldscore_far.py --npz $R/idealized/$k.npz --ldw $O/ldw/$k.npz \
    --bed-pattern "$R/variant_sets/${k}_chr{c}" --chroms ${CHR[$k]} --seed 202611134${X[$k]} --out $O/ldfar/$k.npz &
done
wait
sim() { local k=$1 m=$2
  step sim_${k}_m$m $O/sim/${k}_m$m.npz python3 engine/simulate_loco_limit.py --sim-npz $R/idealized/$k.npz --bed-pattern "$R/variant_sets/${k}_chr{c}" \
    --chroms ${CHR[$k]} --d-bg ${D[$k]} --m-bg $m --reps 200 --procs 50 --seed 202611133${X[$k]} --out $O/sim/${k}_m$m.npz; }
for m in 10000 100000; do
  sim DUR $m & sim EUR $m & wait
  sim HOLbull $m & sim HOLcow $m & wait
done
echo "all done"
