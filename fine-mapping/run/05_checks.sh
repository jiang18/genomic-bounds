#!/bin/bash
# Checks (Section S18): sample size (nested subsets of the cows), candidate region (+-2 Mb), strong proxies 1-2 Mb away, and imputation
# (Holstein bulls, chromosome 25: imputed vs observed genotypes). Run after 03_loco.sh and 04_sample_size_subsets.sh.
cd "$(dirname "$0")/.."
R=results
mkdir -p $R/logs $R/sample_size/ldw $R/candidate_region $R/imputation
step() { local tag=$1 out=$2; shift 2
  [ -s $out ] && { echo "SKIP $tag"; return 0; }
  echo "START $tag $(date '+%m-%d %H:%M')"
  "$@" > $R/logs/checks_$tag.log 2>&1 && echo "DONE $tag $(date '+%m-%d %H:%M')" || { echo "FAIL $tag"; return 1; }; }
declare -A CHR=([DUR]=1-18 [HOLbull]=1-29 [HOLcow]=1-29 [EUR]=1-22)
declare -A NAME=([DUR]=Duroc [HOLbull]="Holstein bulls" [HOLcow]="Holstein cows" [EUR]="Human EUR")
for k in DUR HOLbull HOLcow EUR; do
  step proxies_$k $R/candidate_region/${k}_metric.npz python3 engine/check_distant_proxies.py --npz $R/idealized/$k.npz --bed-pattern "$R/variant_sets/${k}_chr{c}" \
    --chroms ${CHR[$k]} --population "${NAME[$k]}" --out $R/candidate_region/${k}_metric.npz --procs 100
done
i=0
for n in 191 247 525; do
  i=$((i + 1)); B="$R/sample_size/bed/HOLcow_n${n}_chr{c}"
  step subset_fm_n$n $R/sample_size/HOLcow_n$n.npz python3 engine/simulate_idealized.py --bed-pattern "$B" --chroms 1-29 \
    --causal-tsv $R/causal/HOLcow.tsv.gz --class-share-npz $R/causal/HOLcow.npz --out $R/sample_size/HOLcow_n$n.npz --procs 100 --seed 202611137$i || continue
  step subset_ldw_n$n $R/sample_size/ldw/HOLcow_n$n.npz python3 engine/ldscore_windows.py --npz $R/sample_size/HOLcow_n$n.npz --bed-pattern "$B" \
    --chroms 1-29 --out $R/sample_size/ldw/HOLcow_n$n.npz --procs 100 || continue
done
for k in DUR HOLbull; do
  s=$([ $k = DUR ] && echo 2026111381 || echo 2026111382)
  step region_$k $R/candidate_region/${k}_pm2mb.npz python3 engine/simulate_idealized.py --bed-pattern "$R/variant_sets/${k}_chr{c}" --chroms ${CHR[$k]} \
    --causal-tsv $R/causal/$k.tsv.gz --class-share-npz $R/causal/$k.npz --out $R/candidate_region/${k}_pm2mb.npz \
    --window 2000000 --min-end-dist 2000000 --procs 100 --seed $s
done
[ -s $R/imputation/HOLbull_chr25_obs.bed ] || { cut -f2 $R/variant_sets/HOLbull_chr25.bim > $R/imputation/vset_chr25_ids.txt;
  plink2 --pfile cattle/pgen/gq20.chr25 --keep cattle/rel/Holstein_gq20.unrel.txt --extract $R/imputation/vset_chr25_ids.txt --cow \
    --make-bed --threads 8 --out $R/imputation/HOLbull_chr25_obs > /dev/null; }
step imputation $R/figure_data/imputation_check.csv python3 engine/check_imputation.py
step summary $R/candidate_region/pm2mb_vs_pm1mb.tsv python3 engine/summarize_checks.py
echo "all done"
