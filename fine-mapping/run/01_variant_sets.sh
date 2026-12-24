#!/bin/bash
# Variant set of each population, in the unrelated sample (Section S16): HWE mid-p >= 1e-6 added to the source QC and MAF >= 1%.
# The input file sets (one per chromosome) are named in the last lines. Then run engine/select_causal_variants.py.
cd "$(dirname "$0")/.."
O=results/variant_sets; mkdir -p $O
one() { pop=$1 src=$2 c=$3 f=$4
  plink2 --bfile ${src}$c $f --hardy midp --threads 2 --out $O/${pop}_chr$c > /dev/null 2>&1 &&
  plink2 --bfile ${src}$c $f --hwe 1e-6 midp --make-bed --threads 2 --out $O/${pop}_chr$c > /dev/null 2>&1 &&
  echo "OK $pop $c" || echo "FAIL $pop $c"; }
export -f one; export O
{ for c in $(seq 1 18); do echo "DUR public_data/final/bed/SWIM_DUR_scau_unrel_chr $c"; done
  for c in $(seq 1 29); do echo "HOLbull cattle/finemap_bed_imp/1KB_Holstein_chr $c --cow"; echo "HOLcow cattle/himp/bed/HOLimp_unrel_chr $c --cow"; done
  for c in $(seq 1 22); do echo "EUR human/bed/EUR_chr $c"; done; } | xargs -P 16 -L 1 bash -c 'one $0 $1 $2 $3' | grep -c OK
echo "all done"
