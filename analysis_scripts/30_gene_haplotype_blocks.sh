#!/usr/bin/env bash
set -euo pipefail

cd /mnt/c/BRCA_October26
mkdir -p analysis/haplotypes/input analysis/haplotypes/blocks logs

exec > >(tee logs/30_gene_haplotype_blocks.log) 2>&1

if ! command -v plink1.9 >/dev/null 2>&1; then
    sudo apt-get update
    sudo apt-get install -y plink1.9
fi

plink1.9 --version

for GENE in BRCA1 BRCA2; do
    for POP in AFR AMR EAS EUR SAS; do
        INPUT="analysis/haplotypes/input/${GENE}_gene_${POP}"
        OUT="analysis/haplotypes/blocks/${GENE}_gene_${POP}"

        printf '\n=== Preparing %s gene: %s ===\n' "$GENE" "$POP"

        plink2 \
            --pfile "analysis/regions/${GENE}_gene" \
            --keep "metadata/keep/${POP}.txt" \
            --mac 1 \
            --make-bed \
            --memory 8000 \
            --threads 4 \
            --out "$INPUT"

        printf '\n=== Detecting blocks: %s %s ===\n' "$GENE" "$POP"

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

        echo "First block records:"
        head -n 5 "${OUT}.blocks.det"
    done
done

echo
echo "GENE-BOUNDARY BLOCK DETECTION COMPLETE: 10 analyses."
echo "Primary datasets unchanged."
echo "Haplotype frequencies remain pending."
