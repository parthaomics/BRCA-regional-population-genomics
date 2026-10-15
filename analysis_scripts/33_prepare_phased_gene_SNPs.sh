#!/usr/bin/env bash
set -euo pipefail

cd /mnt/c/BRCA_October26
mkdir -p analysis/haplotypes/phased tables logs

exec > >(tee logs/33_prepare_phased_gene_SNPs.log) 2>&1

for GENE in BRCA1 BRCA2; do
    plink2 \
        --pfile "analysis/regions/${GENE}_gene" \
        --snps-only just-acgt \
        --export vcf bgz id-paste=iid \
        --memory 8000 \
        --threads 4 \
        --out "analysis/haplotypes/phased/${GENE}_gene_SNPs"

    bcftools index -f -t \
        "analysis/haplotypes/phased/${GENE}_gene_SNPs.vcf.gz"
done

python3 - <<'PY'
from pathlib import Path
import csv
import gzip

project = Path("/mnt/c/BRCA_October26")
expected_samples = set()

with (project / "metadata/primary_population_labels.tsv").open() as handle:
    header = handle.readline().split()
    iid_column = header.index("IID")
    for line in handle:
        if line.strip():
            expected_samples.add(line.split()[iid_column])

if len(expected_samples) != 2503:
    raise ValueError("Expected 2,503 unique primary-cohort samples.")

report = project / "tables/phased_gene_SNP_checks.tsv"

with report.open("w", newline="") as output:
    writer = csv.writer(output, delimiter="\t")
    writer.writerow([
        "gene", "samples", "SNPs",
        "phased_heterozygous_genotypes",
        "unphased_heterozygous_genotypes",
        "missing_genotypes", "block_markers_verified"
    ])

    for gene in ("BRCA1", "BRCA2"):
        path = project / "analysis/haplotypes/phased" / (
            f"{gene}_gene_SNPs.vcf.gz"
        )

        variants = set()
        phased_het = unphased_het = missing = 0
        samples = None

        with gzip.open(path, "rt") as handle:
            for line in handle:
                if line.startswith("##"):
                    continue
                fields = line.rstrip("\n").split("\t")

                if line.startswith("#CHROM"):
                    samples = fields[9:]
                    if len(samples) != len(set(samples)):
                        raise ValueError(f"Duplicate samples in {path}")
                    if set(samples) != expected_samples:
                        raise ValueError(f"Sample mismatch in {path}")
                    continue

                if samples is None:
                    raise ValueError(f"Missing VCF header in {path}")

                vid, ref, alt = fields[2:5]
                if vid in variants:
                    raise ValueError(f"Duplicate variant ID: {vid}")
                variants.add(vid)

                if ref not in "ACGT" or len(ref) != 1 or \
                   alt not in "ACGT" or len(alt) != 1:
                    raise ValueError(f"Non-biallelic SNP: {vid}")

                formats = fields[8].split(":")
                gt_index = formats.index("GT")

                if len(fields[9:]) != len(samples):
                    raise ValueError(f"Genotype-column mismatch: {vid}")

                for sample_field in fields[9:]:
                    gt = sample_field.split(":")[gt_index]
                    if "." in gt:
                        missing += 1
                        continue

                    alleles = gt.replace("|", "/").split("/")
                    if len(alleles) != 2 or any(
                        allele not in ("0", "1") for allele in alleles
                    ):
                        raise ValueError(f"Unexpected genotype {gt}: {vid}")

                    if alleles[0] != alleles[1]:
                        if "|" in gt:
                            phased_het += 1
                        else:
                            unphased_het += 1

        if not variants or phased_het == 0:
            raise ValueError(f"No SNPs or phased heterozygotes in {path}")

        if unphased_het or missing:
            raise ValueError(
                f"{gene}: {unphased_het} unphased heterozygotes; "
                f"{missing} missing genotypes. Stop before haplotype counting."
            )

        block_markers = set()
        for pop in ("AFR", "AMR", "EAS", "EUR", "SAS"):
            block_file = project / "analysis/haplotypes/SNP_only/blocks" / (
                f"{gene}_gene_{pop}.blocks.det"
            )
            with block_file.open() as handle:
                next(handle)
                for line in handle:
                    if line.strip():
                        block_markers.update(line.split()[5].split("|"))

        absent = block_markers - variants
        if absent:
            raise ValueError(
                f"{gene}: block markers absent from VCF: {sorted(absent)[:5]}"
            )

        writer.writerow([
            gene, len(samples), len(variants),
            phased_het, unphased_het, missing, len(block_markers)
        ])

        print(
            f"PASS: {gene}: {len(samples)} samples; "
            f"{len(variants)} SNPs; "
            f"{phased_het:,} phased heterozygotes; "
            f"all {len(block_markers)} block markers present."
        )

print("\nPHASE CHECKS PASSED.")
print("Original datasets and block reports preserved.")
print("Haplotype frequencies have not yet been counted.")
PY
