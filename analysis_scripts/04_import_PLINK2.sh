#!/usr/bin/env bash
set -euo pipefail

cd /mnt/c/BRCA_October26
mkdir -p qc logs
exec > >(tee logs/04_import_PLINK2.log) 2>&1

plink2 --version

for CHR in 17 13; do
    printf '\nImporting chromosome %s\n' "$CHR"

    plink2 \
        --vcf "prepared/chr${CHR}_2504_smallvariants_GRCh38.vcf.gz" \
        --double-id \
        --set-all-var-ids '@:#:$r:$a' \
        --new-id-max-allele-len 10000 \
        --make-pgen \
        --memory 8000 \
        --threads 4 \
        --out "qc/chr${CHR}_raw"

    printf '\nChromosome %s import summary:\n' "$CHR"
    grep -E 'samples|variants|remaining|Writing' \
        "qc/chr${CHR}_raw.log"
done

echo
echo "IMPORT COMPLETE — missingness and MAF filtering remain pending."
