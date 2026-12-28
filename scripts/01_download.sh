#!/usr/bin/env bash
# Step 1. Get 1000 Genomes phase 3 genotypes (GRCh37), about 1.2 GB, from Zenodo record 6614170.
set -euo pipefail; source config.sh; mkdir -p "$DATA"
URL=https://zenodo.org/records/6614170/files
get(){ curl -sSfL --retry 5 --retry-delay 5 -C - -o "$DATA/$1" "$URL/$1?download=1"; }
cat > "$DATA/md5.txt" <<'M'
2605aa4f10bb63039f2c1c2cbaf6e2ab  1000G_AFR.bed
f0352b203aeea038b98caa1cc9c352bd  1000G_AMR.bed
d088a6b9c97e1417dbd047e21be4c4c9  1000G_EAS.bed
a163c74ea92676c9ada76fe5eb3b2ec9  1000G_EUR.bed
ec8f4db45b26d8ce9a37ec1250bef0e2  1000G_SAS.bed
b19b721c1ac223918a7a6056227e420b  1000G_AFR.fam
f12c7f5df473d13f58fff004bce68749  1000G_AMR.fam
dedcf63010b2d0cd3061fa4e528d053f  1000G_EAS.fam
669a4260fda7a9e1dd7df374aff294ea  1000G_EUR.fam
9f2167defd3a0a22eddb0ffdaaf7aaf0  1000G_SAS.fam
81b1ee40a05ef5be98ad3e496c71d708  1000G_EUR.bim
M
if ! (cd "$DATA" && md5sum -c --quiet md5.txt) >/dev/null 2>&1; then
  while read -r _ f; do
    (cd "$DATA" && grep " $f\$" md5.txt | md5sum -c --quiet) >/dev/null 2>&1 && continue
    echo "downloading $f"; get "$f"
  done < "$DATA/md5.txt"
fi
(cd "$DATA" && md5sum -c md5.txt)
# All five groups share one identical variant list, so one .bim serves them all.
for p in $POPS; do [ "$p" = EUR ] || cp "$DATA/1000G_EUR.bim" "$DATA/1000G_$p.bim"; done
