#!/usr/bin/env bash
set -euo pipefail

cd /mnt/c/BRCA_October26
mkdir -p prepared logs
exec > >(tee logs/03_prepare_chromosomes.log) 2>&1

printf 'chromosome\tsamples\tvariants\n' \
    > logs/03_preparation_counts.tsv

for CHR in 17 13; do
    VCF="raw/GRCh38/1kGP_high_coverage_Illumina.chr${CHR}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
    REF="reference/chr${CHR}.fa"
    OUT="prepared/chr${CHR}_2504_smallvariants_GRCh38.vcf.gz"

    printf '\nPreparing chromosome %s\n' "$CHR"

    bcftools view \
        -r "chr${CHR}" \
        -S metadata/original_2504_sample_ids.txt \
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
    | bcftools sort -m 1G -Oz -o "$OUT"

    bcftools index -f -t "$OUT"

    NSAMPLES=$(bcftools query -l "$OUT" | wc -l)
    NVARIANTS=$(bcftools index -n "$OUT")

    if [ "$NSAMPLES" -ne 2504 ] || [ "$NVARIANTS" -eq 0 ]; then
        echo "ERROR: unexpected sample count or zero variants."
        exit 1
    fi

    printf '%s\t%s\t%s\n' "$CHR" "$NSAMPLES" "$NVARIANTS" \
        >> logs/03_preparation_counts.tsv

    printf 'PASS: chromosome %s; %s samples; %s variants\n' \
        "$CHR" "$NSAMPLES" "$NVARIANTS"
done

printf '\nPreparation completed:\n'
cat logs/03_preparation_counts.tsv
