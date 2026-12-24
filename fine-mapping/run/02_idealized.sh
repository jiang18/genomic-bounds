#!/bin/bash
# Idealized bound (Section S17.1): four populations, unrelated samples, 50,000 sampled causal variants each.
cd "$(dirname "$0")/.."
R=results
mkdir -p $R/logs $R/idealized
run() { k=$1 chr=$2 seed=$3
  [ -s $R/idealized/$k.npz ] && { echo "SKIP $k"; return; }
  echo "START $k $(date '+%m-%d %H:%M')"
  python3 engine/simulate_idealized.py --bed-pattern "$R/variant_sets/${k}_chr{c}" --chroms $chr --causal-tsv $R/causal/$k.tsv.gz \
    --class-share-npz $R/causal/$k.npz --out $R/idealized/$k.npz --procs 100 --seed $seed > $R/logs/idealized_$k.log 2>&1 \
    && echo "DONE $k $(date '+%m-%d %H:%M')" || echo "FAIL $k"; }
run DUR     1-18 2026111311
run HOLbull 1-29 2026111312
run HOLcow  1-29 2026111313
run EUR     1-22 2026111314
echo "all done"
