#!/usr/bin/env bash
set -euo pipefail

cd /mnt/c/BRCA_October26
mkdir -p logs tables metadata
exec > >(tee logs/06_QC_diagnostics.log) 2>&1

for CHR in 17 13; do
    VCF="raw/GRCh38/1kGP_high_coverage_Illumina.chr${CHR}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"

    # Inspect available quality fields and processing information.
    bcftools view -h "$VCF" \
        > "metadata/chr${CHR}_source_header.txt"

    printf '\n=== Chromosome %s quality-field definitions ===\n' "$CHR"
    grep -E '^##(FILTER|FORMAT|source|reference|assembly|bcftools)' \
        "metadata/chr${CHR}_source_header.txt" || true

    # Count FILTER labels in the original callset.
    bcftools query -f '%FILTER\n' "$VCF" \
        | LC_ALL=C sort \
        | uniq -c \
        > "tables/chr${CHR}_source_FILTER_counts.txt"

    printf '\n=== Chromosome %s FILTER counts ===\n' "$CHR"
    cat "tables/chr${CHR}_source_FILTER_counts.txt"
done

# Check the normalized chromosome-position-REF-ALT IDs.
python3 - <<'PY'
from pathlib import Path
import csv

summary = []

for chrom in (17, 13):
    path = Path(f"qc/chr{chrom}_raw.pvar")
    seen = set()
    duplicates = set()
    records = 0

    with path.open() as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            if line.startswith("#"):
                header = line.lstrip("#").rstrip().split("\t")
                id_column = header.index("ID")
                continue
            if not line.strip():
                continue

            variant_id = line.rstrip().split("\t")[id_column]
            records += 1
            if variant_id in seen:
                duplicates.add(variant_id)
            seen.add(variant_id)

    output = Path(f"tables/chr{chrom}_duplicate_variant_ids.txt")
    output.write_text("".join(x + "\n" for x in sorted(duplicates)))
    summary.append((chrom, records, len(seen), len(duplicates)))

    print(
        f"\nChromosome {chrom}: {records} records; "
        f"{len(duplicates)} duplicated variant IDs"
    )

    del seen, duplicates

with Path("tables/duplicate_variant_summary.tsv").open("w") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow([
        "chromosome", "records", "unique_variant_ids",
        "duplicated_variant_ids"
    ])
    writer.writerows(summary)

print("\nDIAGNOSTICS COMPLETE — no variants were removed.")
PY
