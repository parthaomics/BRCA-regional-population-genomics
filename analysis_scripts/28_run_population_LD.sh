#!/usr/bin/env bash
set -euo pipefail

cd /mnt/c/BRCA_October26
mkdir -p analysis/LD logs

exec > >(tee logs/28_run_population_LD.log) 2>&1

for GENE in BRCA1 BRCA2; do
    for DATASET in gene flank1Mb; do
        for POP in AFR AMR EAS EUR SAS; do
            OUT="analysis/LD/${GENE}_${DATASET}_${POP}"

            if [ -s "${OUT}.vcor.gz" ]; then
                gzip -t "${OUT}.vcor.gz"
                printf 'Reusing: %s\n' "${OUT}.vcor.gz"
                continue
            fi

            printf '\n=== LD: %s %s %s ===\n' \
                "$GENE" "$DATASET" "$POP"

            plink2 \
                --pfile "analysis/regions/${GENE}_${DATASET}" \
                --keep "metadata/keep/${POP}.txt" \
                --mac 1 \
                --r2-unphased \
                --ld-window 999999 \
                --ld-window-kb 1000 \
                --ld-window-r2 0 \
                --memory 8000 \
                --threads 4 \
                --out "$OUT"

            if [ ! -s "${OUT}.vcor" ]; then
                echo "ERROR: missing LD output for $OUT"
                exit 1
            fi

            gzip -f "${OUT}.vcor"
            gzip -t "${OUT}.vcor.gz"
        done
    done
done

echo
echo "POPULATION LD COMPLETE: 20 reports."
echo "Primary datasets unchanged."
