#!/usr/bin/env bash
# Step 2. Join the five ancestry groups, then remove unreliable variants and related people.
set -euo pipefail; source config.sh; mkdir -p "$WORK" results
PL="--threads $THREADS --memory $MEM_MB"
# 2a. Merge people from the five groups
: > "$WORK/merge.txt"; printf '#IID\tSUPERPOP\n' > "$WORK/pop.tsv"
for p in $POPS; do
  [ "$p" = AFR ] || echo "$DATA/1000G_$p" >> "$WORK/merge.txt"
  awk -v p=$p '{print $2"\t"p}' "$DATA/1000G_$p.fam" >> "$WORK/pop.tsv"
  awk '{print $1"\t"$2}' "$DATA/1000G_$p.fam" > "$WORK/$p.keep"
done
plink --bfile "$DATA/1000G_AFR" --merge-list "$WORK/merge.txt" --allow-no-sex --make-bed --out "$WORK/merged" $PL > /dev/null
# 2b. Basic filters: autosomes, simple SNPs, one record per ID, few missing calls, common variants
plink2 --bfile "$WORK/merged" --autosome --snps-only just-acgt --max-alleles 2 --rm-dup exclude-all \
  --geno 0.02 --mind 0.02 --maf $MAF --make-pgen --out "$WORK/qc1" $PL > /dev/null
# 2c. Hardy-Weinberg WITHIN each group. Testing all groups together would wrongly remove
#     good variants just because their frequency differs between ancestries.
for p in $POPS; do
  plink2 --pfile "$WORK/qc1" --keep "$WORK/$p.keep" --hardy --freq --out "$WORK/hwe_$p" $PL > /dev/null
  awk -v t=$HWE 'NR>1 && $NF!="NA" && $NF+0<t {print $2}' "$WORK/hwe_$p.hardy"
done | sort -u > "$WORK/hwe_fail.txt"
plink2 --pfile "$WORK/qc1" --exclude "$WORK/hwe_fail.txt" --make-pgen --out "$WORK/qc2" $PL > /dev/null
# 2d. Remove one person from each closely related pair
plink2 --pfile "$WORK/qc2" --king-cutoff $KING --out "$WORK/king" $PL > /dev/null
plink2 --pfile "$WORK/qc2" --keep "$WORK/king.king.cutoff.in.id" --make-pgen --out "$WORK/qc" $PL > /dev/null
n(){ grep -vc '^#' "$1"; }
{ printf 'step\tpeople\tvariants\n'
  printf 'merged\t%s\t%s\n' "$(wc -l < "$WORK/merged.fam")" "$(wc -l < "$WORK/merged.bim")"
  printf 'autosomal common SNPs\t%s\t%s\n' "$(n "$WORK/qc1.psam")" "$(n "$WORK/qc1.pvar")"
  printf 'after Hardy-Weinberg\t%s\t%s\n' "$(n "$WORK/qc2.psam")" "$(n "$WORK/qc2.pvar")"
  printf 'after relatedness\t%s\t%s\n' "$(n "$WORK/qc.psam")" "$(n "$WORK/qc.pvar")"
} | tee results/qc_counts.tsv
