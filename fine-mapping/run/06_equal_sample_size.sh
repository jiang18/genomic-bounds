#!/bin/bash
# Equal sample size (Section S18.2): 191 of the 247 unrelated bulls and 191 of the 525 unrelated EUR individuals (seed 2026111501), from the
# variant set (HWE from the full sample kept), with MAF >= 1% applied again within the subset. Run after 05_checks.sh.
cd "$(dirname "$0")/.."
R=results; C=$R/equal_size
mkdir -p $R/logs $C/ids $C/bed $C/ldw
python3 - <<'EOF' || { echo "FAIL ids"; exit 1; }
import numpy as np, pandas as pd
R = "results"; rng = np.random.default_rng(2026111501)
for k in ["HOLbull", "EUR"]:
    f = pd.read_csv(f"{R}/variant_sets/{k}_chr1.fam", sep=r"\s+", header=None, dtype=str)
    s = f.iloc[np.sort(rng.choice(len(f), 191, replace=False)), :2]
    s.to_csv(f"{R}/equal_size/ids/{k}_n191.txt", sep="\t", header=False, index=False)
    print(f"{k}: 191 of {len(f)} drawn")
EOF
declare -A NC=([HOLbull]=29 [EUR]=22)
for k in HOLbull EUR; do
  cow=$([ $k = HOLbull ] && echo --cow)
  for c in $(seq 1 ${NC[$k]}); do
    [ -s $C/bed/${k}_n191_chr$c.bed ] && continue
    plink2 --bfile $R/variant_sets/${k}_chr$c --keep $C/ids/${k}_n191.txt --maf 0.01 $cow --make-bed --threads 4 \
      --out $C/bed/${k}_n191_chr$c > /dev/null 2>&1 || { echo "FAIL bed $k $c"; exit 1; }
  done
  echo "beds $k n191: $(cat $C/bed/${k}_n191_chr*.bim | wc -l) variants (full: $(cat $R/variant_sets/${k}_chr*.bim | wc -l))"
done
step() { local tag=$1 out=$2; shift 2
  [ -s $out ] && { echo "SKIP $tag"; return 0; }
  echo "START $tag $(date '+%m-%d %H:%M')"
  "$@" > $R/logs/equal_size_$tag.log 2>&1 && echo "DONE $tag $(date '+%m-%d %H:%M')" || { echo "FAIL $tag"; return 1; }; }
for k in HOLbull EUR; do
  s=$([ $k = HOLbull ] && echo 1 || echo 2); B="$C/bed/${k}_n191_chr{c}"; ch=1-${NC[$k]}
  step fm_$k $C/${k}_n191.npz python3 engine/simulate_idealized.py --bed-pattern "$B" --chroms $ch --causal-tsv $R/causal/$k.tsv.gz \
    --class-share-npz $R/causal/$k.npz --out $C/${k}_n191.npz --procs 100 --seed 202611151$s || exit 1
  step ldw_$k $C/ldw/${k}_n191.npz python3 engine/ldscore_windows.py --npz $C/${k}_n191.npz --bed-pattern "$B" --chroms $ch \
    --out $C/ldw/${k}_n191.npz --procs 100 || exit 1
done
python3 engine/summarize_checks.py > $R/logs/equal_size_summary.log 2>&1 && echo "DONE summary" || { echo "FAIL summary"; exit 1; }
echo "all done"
