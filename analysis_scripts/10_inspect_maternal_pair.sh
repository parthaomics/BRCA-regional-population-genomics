#!/usr/bin/env bash
set -euo pipefail

cd /mnt/c/BRCA_October26

{
    echo "=== Original pedigree records ==="
    head -n 1 metadata/1000G_phase3_pedigree.ped
    awk -F '\t' '$2=="NA20317" || $2=="NA20318"' \
        metadata/1000G_phase3_pedigree.ped

    for CHR in 17 13; do
        printf '\n=== Chromosome %s missingness ===\n' "$CHR"
        awk 'NR==1 || $2=="NA20317" || $2=="NA20318"' \
            "qc/chr${CHR}_missingness.smiss"
    done
} 2>&1 | tee logs/10_inspect_maternal_pair.log
