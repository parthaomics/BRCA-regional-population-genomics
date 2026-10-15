#!/usr/bin/env bash
set -euo pipefail

cd /mnt/c/BRCA_October26
exec > >(tee logs/02_test_BRCA2.log) 2>&1

VCF="raw/GRCh38/1kGP_high_coverage_Illumina.chr13.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
SAMPLES="metadata/original_2504_sample_ids.txt"
REF="reference/chr13.fa"
OUT="prepared/BRCA2_test_GRCh38.vcf.gz"

# Select the proposed cohort and biallelic SNPs/indels.
# This interval is a preparation test, not the final dataset definition.
bcftools view \
    -r chr13:32315077-32400268 \
    -S "$SAMPLES" \
    -m2 -M2 -v snps,indels \
    -Ov "$VCF" \
| awk 'BEGIN {FS=OFS="\t"}
       /^#/ {print; next}
       {
           d=length($4)-length($5)
           if(d<0) d=-d
           if($4~/^[ACGT]+$/ && $5~/^[ACGT]+$/ && d<50) print
       }' \
| bcftools norm -f "$REF" -c e -Ou \
| bcftools sort -Oz -o "$OUT"

bcftools index -f -t "$OUT"

SAMPLE_COUNT=$(bcftools query -l "$OUT" | wc -l)
VARIANT_COUNT=$(bcftools index -n "$OUT")

if [ "$SAMPLE_COUNT" -ne 2504 ] || [ "$VARIANT_COUNT" -eq 0 ]; then
    echo "ERROR: unexpected sample count or zero variants."
    exit 1
fi

printf '\nPASS: %s samples; %s variants\n' \
    "$SAMPLE_COUNT" "$VARIANT_COUNT"
echo "Reference normalization completed without REF mismatch."
