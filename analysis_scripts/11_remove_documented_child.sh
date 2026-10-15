#!/usr/bin/env bash
set -euo pipefail

cd /mnt/c/BRCA_October26
exec > >(tee logs/11_remove_documented_child.log) 2>&1

printf 'NA20318\tNA20318\n' \
    > metadata/primary_cohort_exclusions.txt

printf 'sample\treason\nNA20318\tDocumented child of retained sample NA20317\n' \
    > tables/primary_cohort_exclusion_reasons.tsv

for CHR in 17 13; do
    plink2 \
        --pfile "qc/chr${CHR}_raw" \
        --keep metadata/QC_keep_samples.txt \
        --remove metadata/primary_cohort_exclusions.txt \
        --geno 0.05 \
        --make-pgen \
        --memory 8000 --threads 4 \
        --out "qc/chr${CHR}_primary_missingness_pass"

    plink2 \
        --pfile "qc/chr${CHR}_primary_missingness_pass" \
        --maf 0.01 \
        --make-pgen \
        --memory 8000 --threads 4 \
        --out "qc/chr${CHR}_primary_qc"
done

python3 - <<'PY'
from pathlib import Path

with Path("tables/primary_QC_counts.tsv").open("w") as out:
    out.write("chromosome\tsamples\tvariants\n")
    for chrom in (17, 13):
        prefix = Path(f"qc/chr{chrom}_primary_qc")
        with prefix.with_suffix(".psam").open() as handle:
            samples = sum(1 for line in handle if line.strip()) - 1
        with prefix.with_suffix(".pvar").open() as handle:
            variants = sum(
                1 for line in handle
                if line.strip() and not line.startswith("#")
            )
        assert samples == 2503, f"Unexpected sample count: {samples}"
        assert variants > 0
        out.write(f"{chrom}\t{samples}\t{variants}\n")

print(Path("tables/primary_QC_counts.tsv").read_text())
PY

echo "Original 2,504-sample datasets preserved."
echo "Population-specific QC and remaining relatedness assessment are pending."
