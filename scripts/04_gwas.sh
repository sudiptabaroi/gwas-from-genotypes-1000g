#!/usr/bin/env bash
# Step 4. Simulate the trait, then run the GWAS twice: without and with ancestry correction.
set -euo pipefail; source config.sh
PL="--threads $THREADS --memory $MEM_MB"
python scripts/simulate_trait.py --work "$WORK" --seeds $SEED $SEED --out "$WORK/sim"
plink2 --pfile "$WORK/qc" --pheno "$WORK/sim.pheno" --glm allow-no-covars \
  --out "$WORK/gwas_raw" $PL > /dev/null
plink2 --pfile "$WORK/qc" --pheno "$WORK/sim.pheno" --covar "$WORK/pca.eigenvec" --covar-variance-standardize \
  --glm hide-covar --out "$WORK/gwas_pc" $PL > /dev/null
# Group neighbouring hits into independent loci
plink2 --pfile "$WORK/qc" --clump "$WORK/gwas_pc.trait$SEED.glm.linear" --clump-p1 5e-8 --clump-p2 1e-4 \
  --clump-r2 0.1 --clump-kb 1000 --out "$WORK/clump" $PL > /dev/null
