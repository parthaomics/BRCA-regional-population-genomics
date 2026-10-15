#!/usr/bin/env bash
set -euo pipefail

cd /mnt/c/BRCA_October26
mkdir -p analysis/haplotypes/SNP_only/input \
         analysis/haplotypes/SNP_only/blocks \
         tables logs

exec > >(tee logs/31_SNP_only_block_sensitivity.log) 2>&1

for GENE in BRCA1 BRCA2; do
    for POP in AFR AMR EAS EUR SAS; do
        INPUT="analysis/haplotypes/SNP_only/input/${GENE}_gene_${POP}"
        OUT="analysis/haplotypes/SNP_only/blocks/${GENE}_gene_${POP}"

        printf '\n=== SNP-only blocks: %s %s ===\n' "$GENE" "$POP"

        plink2 \
            --pfile "analysis/regions/${GENE}_gene" \
            --keep "metadata/keep/${POP}.txt" \
            --snps-only just-acgt \
            --mac 1 \
            --make-bed \
            --memory 8000 \
            --threads 4 \
            --out "$INPUT"

        plink1.9 \
            --bfile "$INPUT" \
            --blocks no-pheno-req \
            --blocks-max-kb 200 \
            --blocks-min-maf 0.05 \
            --blocks-strong-lowci 0.70 \
            --blocks-strong-highci 0.98 \
            --blocks-recomb-highci 0.90 \
            --blocks-inform-frac 0.95 \
            --memory 8000 \
            --threads 4 \
            --out "$OUT"

        if [ ! -f "${OUT}.blocks.det" ]; then
            echo "ERROR: missing block report for $GENE $POP"
            exit 1
        fi
    done
done

echo
echo "SNP-ONLY BLOCK SENSITIVITY COMPLETE."
echo "Original block reports and primary datasets preserved."
