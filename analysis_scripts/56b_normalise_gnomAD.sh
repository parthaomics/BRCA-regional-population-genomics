#!/usr/bin/env bash
set -euo pipefail
cd /mnt/c/BRCA_October26
exec > >(tee logs/56b_normalise_gnomAD.log) 2>&1

REF=$(cat metadata/VEP116_fresh_reference_path.txt)

printf 'chr13\t13\nchr17\t17\n' \
    > metadata/gnomAD_chromosome_name_map.tsv

for CHR in 13 17; do
    OUT="analysis/annotation/gnomAD/chr${CHR}"

    echo "=== Normalising chromosome ${CHR} ==="

    bcftools annotate \
        --rename-chrs metadata/gnomAD_chromosome_name_map.tsv \
        -Ou "${OUT}_smallvariants.vcf" \
    | bcftools norm \
        -f "$REF" -c e \
        --old-rec-tag GNOMAD_ORIG -Ou \
    | bcftools sort \
        -Oz -o "${OUT}_smallvariants_normalised.vcf.gz"

    gzip -t "${OUT}_smallvariants_normalised.vcf.gz"
    bcftools index -f -t \
        "${OUT}_smallvariants_normalised.vcf.gz"

    EXPECTED=$(bcftools view -H "${OUT}_smallvariants.vcf" | wc -l)
    ACTUAL=$(bcftools index -n "${OUT}_smallvariants_normalised.vcf.gz")

    if [ "$EXPECTED" -ne "$ACTUAL" ]; then
        echo "ERROR: record counts differ."
        exit 1
    fi

    printf 'PASS: chromosome %s; %s records retained.\n' \
        "$CHR" "$ACTUAL"
done

sha256sum \
    analysis/annotation/gnomAD/chr*_source.vcf.gz \
    analysis/annotation/gnomAD/chr*_smallvariants_normalised.vcf.gz \
    reference/gnomAD_genomes_v4.1/indexes/chr*.tbi \
    > metadata/gnomAD_regional_files.sha256

echo "NORMALISATION CHECKS PASSED."
echo "Chromosome names harmonised; no coordinate liftover performed."
echo "Source FILTER labels retained. Allele matching remains pending."
