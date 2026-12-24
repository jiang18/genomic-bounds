#!/bin/bash
# Nested random subsets of the 1,257 unrelated Holstein cows (n = 525 > 247 > 191; seed 2026111361; Section S18.1), from the variant
# set (HWE from the full sample kept), with MAF >= 1% applied again within the subset. ID lists: results/sample_size/ids/.
cd "$(dirname "$0")/.."
R=results
mkdir -p $R/logs $R/sample_size/bed
for n in 191 247 525; do for c in $(seq 1 29); do
  plink2 --bfile $R/variant_sets/HOLcow_chr$c --keep $R/sample_size/ids/HOLcow_n$n.txt --maf 0.01 --cow --make-bed --threads 4 \
    --out $R/sample_size/bed/HOLcow_n${n}_chr$c > /dev/null 2>&1 || echo "FAIL $n $c"
done; echo "n$n done: $(cat $R/sample_size/bed/HOLcow_n${n}_chr*.bim | wc -l) variants"; done
