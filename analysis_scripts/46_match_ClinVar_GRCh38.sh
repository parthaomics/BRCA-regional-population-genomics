#!/usr/bin/env bash
set -euo pipefail

PROJECT="/mnt/c/BRCA_October26"
SOURCE="$PROJECT/reference/ClinVar_GRCh38/clinvar.vcf.gz"
OUT="$PROJECT/analysis/annotation/ClinVar"

cd "$PROJECT"
mkdir -p "$OUT"
exec > >(tee logs/46_match_ClinVar_GRCh38.log) 2>&1

REF=$(cat metadata/VEP116_fresh_reference_path.txt)

echo "=== Verifying the saved ClinVar snapshot ==="
sha256sum -c metadata/ClinVar_GRCh38_download.sha256

echo "=== Extracting chromosomes 13 and 17 ==="
bcftools view -r 13,17 -Ov \
    -o "$OUT/ClinVar_chr13_chr17.vcf" "$SOURCE"

echo "=== Checking allele representation ==="
python3 - <<'PY'
from pathlib import Path
from collections import Counter
import re

p = Path("/mnt/c/BRCA_October26/analysis/annotation/ClinVar")
counts = Counter()

with (p / "ClinVar_chr13_chr17.vcf").open() as src, \
     (p / "ClinVar_small_sequence_variants.vcf").open("w") as dst:

    for line in src:
        if line.startswith("#"):
            dst.write(line)
            continue

        fields = line.rstrip().split("\t")
        ref, alt = fields[3], fields[4]
        counts["source_records"] += 1

        if "," in alt:
            counts["multiallelic_records"] += 1
            continue

        if not all(re.fullmatch(r"[ACGT]+", x) for x in (ref, alt)):
            counts["non_sequence_records"] += 1
            continue

        if ref == alt:
            counts["non_variant_records"] += 1
            continue

        if abs(len(ref) - len(alt)) >= 50:
            counts["outside_small_variant_definition"] += 1
            continue

        counts["retained_records"] += 1
        dst.write(line)

report = "\n".join(f"{k}\t{v}" for k, v in sorted(counts.items()))
(p / "ClinVar_preparation_counts.tsv").write_text(
    "category\trecords\n" + report + "\n"
)
print(report)

if counts["multiallelic_records"]:
    raise ValueError(
        "Multiallelic ClinVar records detected. "
        "Stop for allele-specific field review before matching."
    )
if not counts["retained_records"]:
    raise ValueError("No eligible ClinVar records retained")
PY

echo "=== Normalising ClinVar alleles ==="
# Stop on REF mismatch; preserve separate ClinVar records.
bcftools norm -f "$REF" -c e -Ou \
    "$OUT/ClinVar_small_sequence_variants.vcf" \
    | bcftools sort -Oz \
        -o "$OUT/ClinVar_small_variants_normalised.vcf.gz"

bcftools index -f -t \
    "$OUT/ClinVar_small_variants_normalised.vcf.gz"

echo "=== Matching normalised alleles ==="
python3 - <<'PY'
from pathlib import Path
from collections import defaultdict
import csv
import gzip

p = Path("/mnt/c/BRCA_October26")
out = p / "analysis/annotation/ClinVar"

with (p / "analysis/annotation/input/"
          "BRCA_annotation_variant_inventory.tsv").open() as handle:
    inventory = list(csv.DictReader(handle, delimiter="\t"))

if len(inventory) != 20943:
    raise ValueError("Unexpected input inventory count")

def key(row):
    return (
        row["chromosome"], int(row["position"]),
        row["REF"], row["ALT"]
    )

inputs = {key(r): r for r in inventory}
if len(inputs) != len(inventory):
    raise ValueError("Duplicate input allele keys")

matches = defaultdict(list)
tags = [
    "ALLELEID", "CLNSIG", "CLNREVSTAT", "CLNDN", "CLNDISDB",
    "CLNSIGCONF", "CLNSIGINCL", "CLNHGVS", "GENEINFO", "ORIGIN",
]

with gzip.open(
    out / "ClinVar_small_variants_normalised.vcf.gz", "rt"
) as handle:
    for line in handle:
        if line.startswith("#"):
            continue

        fields = line.rstrip().split("\t")
        allele = (
            fields[0].removeprefix("chr"), int(fields[1]),
            fields[3], fields[4]
        )
        if allele not in inputs:
            continue

        info = dict(
            item.split("=", 1)
            for item in fields[7].split(";") if "=" in item
        )
        record = {
            "ClinVar_variation_ID": fields[2],
            **{tag: info.get(tag, "") for tag in tags},
            "ClinVar_INFO_raw": fields[7],
        }
        matches[allele].append(record)

base = [
    "gene_region", "variant_ID", "chromosome", "position",
    "REF", "ALT", "within_gene_boundaries",
]

# One row per matched input/ClinVar record.
with (out / "ClinVar_exact_match_records.tsv").open(
    "w", newline=""
) as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=base + ["ClinVar_variation_ID"] + tags
                   + ["ClinVar_INFO_raw"],
        delimiter="\t"
    )
    writer.writeheader()
    for row in inventory:
        for record in matches.get(key(row), []):
            writer.writerow({
                **{field: row[field] for field in base},
                **record
            })

# Preserve every input variant, including unmatched variants.
with (out / "ClinVar_match_status_all_variants.tsv").open(
    "w", newline=""
) as handle:
    writer = csv.DictWriter(
        handle, fieldnames=base + ["exact_match", "matched_records"],
        delimiter="\t"
    )
    writer.writeheader()
    for row in inventory:
        records = matches.get(key(row), [])
        writer.writerow({
            **{field: row[field] for field in base},
            "exact_match": int(bool(records)),
            "matched_records": len(records),
        })

summary = []
for gene in ("BRCA1", "BRCA2"):
    for scope in ("gene_boundaries", "gene_plus_1Mb_flanks"):
        rows = [
            r for r in inventory
            if r["gene_region"] == gene and (
                scope == "gene_plus_1Mb_flanks"
                or r["within_gene_boundaries"] == "1"
            )
        ]
        matched = sum(bool(matches.get(key(r))) for r in rows)
        records = sum(len(matches.get(key(r), [])) for r in rows)
        summary.append([
            gene, scope, len(rows), matched, len(rows) - matched, records
        ])

path = out / "ClinVar_match_summary.tsv"
with path.open("w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow([
        "gene_region", "scope", "input_variants",
        "matched_variants", "unmatched_variants", "matched_records"
    ])
    writer.writerows(summary)

print(path.read_text())
print("PASS: matching used normalised chromosome-position-REF-ALT keys.")
print("All 20,943 input variants retained in the match-status inventory.")
print("ClinVar record classifications and review status preserved.")
print("An unmatched variant is not classified as benign.")
print("Gene-boundary and extended-region scopes overlap.")
PY

sha256sum "$OUT/ClinVar_small_variants_normalised.vcf.gz" \
    > metadata/ClinVar_normalised.sha256

echo
echo "CLINVAR MATCHING CHECKS PASSED."
