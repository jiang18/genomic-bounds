#!/bin/bash
# Relatedness pruning with KING: per chromosome, variants with call rate >= 90% and MAF >= 5% within the group
# (filters applied first), then 10,000 random variants per chromosome; merge; KING table (kinship >= 0.0442)
# and greedy pruning at 0.0884 (no pair closer than 2nd degree).
# Usage: prune_relatives.sh <pfile prefix with CHR placeholder, e.g. dir/chrCHR> <ids file> <out prefix> <chromosomes...>
set -euo pipefail
pat=$1; ids=$2; out=$3; shift 3
mkdir -p $(dirname $out)
tmp=$out.tmp; mkdir -p $tmp
: > $tmp/merge.txt
for c in "$@"; do
  pf=${pat//CHR/$c}
  plink2 --pfile $pf --keep $ids --geno 0.1 --maf 0.05 --write-snplist --threads 8 --out $tmp/c$c > /dev/null 2>&1
  python3 -c "
import numpy as np
ids = open('$tmp/c$c.snplist').read().split()
sel = np.random.default_rng(1000 + $c).choice(ids, min(10000, len(ids)), replace=False)
open('$tmp/c$c.sel', 'w').write('\n'.join(sel) + '\n')"
  plink2 --pfile $pf --keep $ids --extract $tmp/c$c.sel --make-pgen --threads 8 --out $tmp/c$c > /dev/null 2>&1
  echo $tmp/c$c >> $tmp/merge.txt
done
plink2 --pmerge-list $tmp/merge.txt pfile --make-pgen --threads 16 --out $tmp/gw > /dev/null 2>&1
plink2 --pfile $tmp/gw --make-king-table --king-table-filter 0.0442 --threads 16 --out $out > /dev/null 2>&1
plink2 --pfile $tmp/gw --king-cutoff 0.0884 --threads 16 --out $out.cut > /dev/null 2>&1
grep -v '^#' $out.cut.king.cutoff.in.id | cut -f1 > $out.unrel.txt
echo "$(basename $out) n=$(wc -l < $ids) variants=$(grep -vc '^#' $tmp/gw.pvar) unrelated=$(wc -l < $out.unrel.txt)"
rm -rf $tmp
