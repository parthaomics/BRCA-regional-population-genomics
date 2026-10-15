#!/usr/bin/env bash
set -euo pipefail

cd /mnt/c/BRCA_October26
mkdir -p analysis/FST_components logs
exec > >(tee logs/26_export_FST_components.log) 2>&1

for GENE in BRCA1 BRCA2; do
    for DATASET in gene flank1Mb; do
        PREFIX="${GENE}_${DATASET}"
        OUT="analysis/FST_components/${PREFIX}_5superpop"

        printf '\n=== Exporting FST components: %s ===\n' "$PREFIX"

        plink2 \
            --pfile "analysis/regions/${PREFIX}" \
            --pheno metadata/primary_population_labels.tsv \
            --pheno-name SUPERPOP \
            --fst SUPERPOP method=wc \
                cols=nobs report-variants \
                vcols=chrom,pos,ref,alt,nobs,fstfrac,fst \
            --memory 8000 \
            --threads 4 \
            --out "$OUT"

        PAIRS=$(awk 'NR>1 {n++} END {print n+0}' \
            "${OUT}.fst.summary")

        if [ "$PAIRS" -ne 10 ]; then
            echo "ERROR: expected 10 population pairs; found $PAIRS."
            exit 1
        fi

        echo "Summary:"
        head -n 4 "${OUT}.fst.summary"

        echo "Example per-variant components:"
        head -n 4 "${OUT}.AFR.AMR.fst.var"
    done
done

echo
echo "COMPONENT EXPORT COMPLETE."
echo "Primary datasets unchanged."
echo "Confidence intervals have not yet been calculated."
