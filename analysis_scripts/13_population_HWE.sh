#!/usr/bin/env bash
set -euo pipefail

cd /mnt/c/BRCA_October26
exec > >(tee logs/13_population_HWE.log) 2>&1

while read -r POP; do
    for CHR in 17 13; do
        printf '\nHWE diagnostic: %s, chromosome %s\n' "$POP" "$CHR"

        plink2 \
            --pfile "qc/chr${CHR}_primary_qc" \
            --keep "metadata/keep/${POP}.txt" \
            --hardy \
            --memory 8000 --threads 4 \
            --out "analysis/HWE/chr${CHR}_${POP}"
    done
done < metadata/26_population_names.txt

echo "HWE REPORTS COMPLETE — no variants removed."
