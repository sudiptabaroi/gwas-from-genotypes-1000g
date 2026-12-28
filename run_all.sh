#!/usr/bin/env bash
# Run the whole main analysis, start to finish.
set -euo pipefail; cd "$(dirname "$0")"
for s in 01_download 02_merge_qc 03_pca 04_gwas; do echo "== $s"; bash "scripts/$s.sh"; done
source config.sh; echo "== 05_figures"; python scripts/05_figures.py
