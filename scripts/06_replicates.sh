#!/usr/bin/env bash
# Step 6 (optional, can be split across computers). Repeat the simulated GWAS many times.
# Usage: bash scripts/06_replicates.sh FIRST_SEED LAST_SEED
# Give each computer a different seed range; the small output files are combined afterwards.
set -euo pipefail; source config.sh
A=$1; B=$2; O="$WORK/rep_${A}_${B}"; mkdir -p results/replicates
PL="--threads $THREADS --memory $MEM_MB"
python scripts/simulate_trait.py --work "$WORK" --seeds $A $B --out "$O"
plink2 --pfile "$WORK/qc" --pheno "$O.pheno" --covar "$WORK/pca.eigenvec" --covar-variance-standardize \
  --glm hide-covar --pfilter 5e-8 --out "$O" $PL > /dev/null
python scripts/score_replicates.py --prefix "$O" --seeds $A $B --out results/replicates/seeds_${A}_${B}.tsv
rm -f "$O".*.glm.linear
