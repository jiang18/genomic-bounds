#!/bin/bash
# Genotypes for the full-GRM simulation (Section S17.2): unpruned samples (331 Duroc, 6,461 Holstein cows, and 480 Holstein bulls) at the
# variant set, and GRM markers from a simple emulation of a 50K SNP chip (one SNV with MAF >= 5% per 50-kb bin, seed 20261113).
# The variants must match the variant set row for row, which check_fullgrm_genotypes.py verifies.
cd "$(dirname "$0")/.."
R=results; O=$R/fullgrm/bed; G=$R/fullgrm/grm
mkdir -p $R/logs $O $G $R/fullgrm/npz
one() { s=$1; c=$2; v=$R/variant_sets/${s}_chr$c
  cut -f2 $v.bim > $O/${s}_chr$c.ids
  case $s in
    DUR)     plink2 --pfile public_data/swim_pgen/chr$c --keep public_data/scau_duroc_ids.txt --extract $O/${s}_chr$c.ids \
               --make-bed --threads 4 --out $O/DUR_chr$c ;;
    HOLcow)  plink2 --pfile cattle/himp/pgen/chr$c --extract $O/${s}_chr$c.ids --make-bed --cow --threads 4 --out $O/HOLcow_chr$c ;;
    HOLbull) plink2 --vcf cattle/beagle/out/chr$c.vcf.gz --keep cattle/ids/Holstein_dp8.txt --set-all-var-ids '@:#:$r:$a' \
               --new-id-max-allele-len 30 truncate --extract $O/${s}_chr$c.ids --cow --make-bed --threads 4 --out $O/HOLbull_chr$c ;;
  esac > /dev/null 2>&1 && plink2 --bfile $O/${s}_chr$c --freq --threads 2 $( [ $s != DUR ] && echo --cow ) --out $O/${s}_chr$c > /dev/null 2>&1 \
    && echo "OK $s chr$c $(wc -l < $O/${s}_chr$c.bim) variants $(wc -l < $O/${s}_chr$c.fam) animals" || echo "FAIL $s chr$c"
}
export -f one; export R O
{ for c in $(seq 1 18); do echo "DUR $c"; done
  for c in $(seq 1 29); do echo "HOLcow $c"; echo "HOLbull $c"; done; } | xargs -P 10 -L 1 bash -c 'one $0 $1'
python3 engine/check_fullgrm_genotypes.py || { echo "FAIL check"; exit 1; }
python3 engine/select_grm_markers.py DUR "$O/DUR_chr{c}" 1 18 $G/DUR_markers
python3 engine/select_grm_markers.py HOLcow "$O/HOLcow_chr{c}" 1 29 $G/HOLcow_markers
python3 engine/select_grm_markers.py HOLbull "$O/HOLbull_chr{c}" 1 29 $G/HOLbull_markers
for s in DUR:18: HOLcow:29:--cow HOLbull:29:--cow; do IFS=: read n k cow <<< "$s"
  for c in $(seq 1 $k); do
    plink2 --bfile $O/${n}_chr$c --extract $G/${n}_markers_chr$c.txt $cow --make-bed --threads 2 --out $G/${n}_chr$c > /dev/null 2>&1 || echo "FAIL grm $n $c"
  done
  echo "GRM markers $n: $(cat $G/${n}_chr*.bim | wc -l)"
done
echo "all done"
