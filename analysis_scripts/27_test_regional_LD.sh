#!/usr/bin/env bash
set -euo pipefail

cd /mnt/c/BRCA_October26
mkdir -p analysis/LD logs
exec > >(tee logs/27_test_regional_LD.log) 2>&1

OUT="analysis/LD/BRCA2_flank1Mb_AFR"

plink2 \
    --pfile analysis/regions/BRCA2_flank1Mb \
    --keep metadata/keep/AFR.txt \
    --mac 1 \
    --r2-unphased \
    --ld-window 999999 \
    --ld-window-kb 1000 \
    --ld-window-r2 0 \
    --memory 8000 \
    --threads 4 \
    --out "$OUT"

if [ ! -s "${OUT}.vcor" ]; then
    echo "ERROR: LD output is missing or empty."
    exit 1
fi

echo
echo "=== LD column names and first records ==="
head -n 6 "${OUT}.vcor"

echo
echo "=== Compressing LD output ==="
gzip -f "${OUT}.vcor"
gzip -t "${OUT}.vcor.gz"

echo
echo "=== Compressed output size ==="
ls -lh "${OUT}.vcor.gz"

echo
echo "LD TEST COMPLETE."
echo "Primary datasets unchanged."
