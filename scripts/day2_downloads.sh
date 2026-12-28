#!/usr/bin/env bash
# Runs on the server while Day 1 runs on the desktop: fetch the Day 2 files.
# Needs only curl. Safe to re-run: it resumes unfinished files.
set -uo pipefail; mkdir -p "${1:-$HOME/day2_data}"; cd "${1:-$HOME/day2_data}"
get(){ # url, filename
  [ -f "$2.done" ] && { echo "have $2"; return; }
  for k in $(seq 1 20); do
    if [ -f "$2" ] && gzip -t "$2" 2>/dev/null; then touch "$2.done"; echo "ok $2"; return; fi
    if curl -sSfL --retry 3 -C - -o "$2" "$1" && gzip -t "$2"; then touch "$2.done"; echo "ok $2"; return; fi
    echo "retry $k: $2"; sleep 20
  done; echo "FAILED $2"; }
get https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006979/Biobank2-British-Bmd-As-C-Gwas-SumStats.txt.gz ebmd_gwas.txt.gz   # 455 MB
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE253nnn/GSE253355/suppl/GSE253355_MSC_Subset_Seurat.rds.gz msc_subset.rds.gz   # 383 MB
ls -lh
