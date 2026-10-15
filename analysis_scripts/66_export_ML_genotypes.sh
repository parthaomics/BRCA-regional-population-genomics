#!/usr/bin/env bash
set -euo pipefail
cd /mnt/c/BRCA_October26
mkdir -p analysis/ML/genotypes logs
exec > >(tee logs/66_export_ML_genotypes.log) 2>&1

python3 scripts/67_check_genotype_exports.py --stage prepare

for DATASET in gene flank1Mb; do
    INPUT="analysis/PCA/combined_${DATASET}"
    OUT="analysis/ML/genotypes/combined_${DATASET}_ALT"

    printf '\n=== Exporting ALT allele counts: %s ===\n' "$DATASET"
    plink2 --pfile "$INPUT" \
        --export A \
        --export-allele "${OUT}.export_alleles.txt" \
        --threads 4 --memory 8000 --out "$OUT"

    plink2 --pfile "$INPUT" --freq counts \
        --threads 4 --memory 8000 --out "${OUT}_counts"

    # A small second representation checks individual genotype values.
    plink2 --pfile "$INPUT" \
        --extract "${OUT}.pilot_ids.txt" \
        --export vcf id-paste=iid \
        --threads 4 --memory 8000 --out "${OUT}_pilot"
done

python3 scripts/67_check_genotype_exports.py --stage verify
