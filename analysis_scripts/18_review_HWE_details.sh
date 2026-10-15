#!/usr/bin/env bash
set -euo pipefail

cd /mnt/c/BRCA_October26

{
    echo "=== Regional HWE genotype counts ==="
    cat tables/BRCA_regional_HWE_genotype_details.tsv

    echo
    echo "=== Normalized indel records at chr17:43364572 ==="
    bcftools query \
        -r chr17:43364572-43364572 \
        -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\n' \
        prepared/chr17_2504_smallvariants_GRCh38.vcf.gz
} 2>&1 | tee logs/18_review_HWE_details.log
