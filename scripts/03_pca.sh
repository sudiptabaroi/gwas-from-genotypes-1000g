#!/usr/bin/env bash
# Step 3. Ancestry PCA on independent variants.
set -euo pipefail; source config.sh
PL="--threads $THREADS --memory $MEM_MB"
# Regions with unusually long LD can take over a PC, so leave them out of the PCA (GRCh37).
cat > "$WORK/longLD.bed" <<'B'
2	134000000	138000000	LCT
6	24000000	36000000	MHC
8	7000000	13000000	inv8p23
17	40000000	45000000	inv17q21
B
plink2 --pfile "$WORK/qc" --exclude bed0 "$WORK/longLD.bed" --indep-pairwise 1000kb 1 0.1 --out "$WORK/prune" $PL > /dev/null
plink2 --pfile "$WORK/qc" --extract "$WORK/prune.prune.in" --pca $N_PCS --out "$WORK/pca" $PL > /dev/null
echo "independent variants used for PCA: $(wc -l < "$WORK/prune.prune.in")"
