#!/usr/bin/env bash
set -euo pipefail

PROJECT="/mnt/c/BRCA_October26"
CACHE="$PROJECT/reference/VEP116_fresh"
VEP="$PROJECT/software/ensembl-vep-116-fresh/vep"
INPUT="$PROJECT/analysis/annotation/input/BRCA_regions_GRCh38_annotation.vcf"
OUTDIR="$PROJECT/analysis/annotation/VEP"
OUTPUT="$OUTDIR/BRCA_regions_VEP116_GRCh38.vcf"

cd "$PROJECT"
mkdir -p "$OUTDIR"
exec > >(tee logs/43_run_full_VEP116.log) 2>&1

REF=$(cat metadata/VEP116_fresh_reference_path.txt)
test -s "$REF"
test -s "$INPUT"
test -s "$CACHE/homo_sapiens/116_GRCh38/info.txt"

echo "=== Running full offline annotation ==="
perl "$VEP" \
    --input_file "$INPUT" \
    --output_file "$OUTPUT" \
    --format vcf --vcf \
    --offline --cache \
    --dir_cache "$CACHE" \
    --cache_version 116 \
    --assembly GRCh38 \
    --species homo_sapiens \
    --fasta "$REF" \
    --check_ref \
    --everything \
    --allele_number \
    --no_stats \
    --force_overwrite

echo "=== Verifying full output and pilot concordance ==="
python3 - <<'PY'
from pathlib import Path
import csv

p = Path("/mnt/c/BRCA_October26")

def read_vcf(path):
    records = []
    csq_header = None
    with path.open() as handle:
        for line in handle:
            if line.startswith("##INFO=<ID=CSQ,"):
                csq_header = line.rstrip()
            elif not line.startswith("#"):
                fields = line.rstrip().split("\t")
                if len(fields) != 8:
                    raise ValueError(f"Malformed VCF record: {path}")
                records.append(fields)
    return records, csq_header

def csq(row):
    info = dict(
        item.split("=", 1)
        for item in row[7].split(";") if "=" in item
    )
    return info.get("CSQ", "")

before, _ = read_vcf(
    p / "analysis/annotation/input/BRCA_regions_GRCh38_annotation.vcf"
)
after, header = read_vcf(
    p / "analysis/annotation/VEP/BRCA_regions_VEP116_GRCh38.vcf"
)

if len(before) != 20943 or len(after) != 20943:
    raise ValueError(
        f"Unexpected counts: input={len(before)}, output={len(after)}"
    )

if [r[:5] for r in before] != [r[:5] for r in after]:
    raise ValueError("Variant coordinates, IDs or alleles changed")

if not header:
    raise ValueError("CSQ definition missing from VEP output")

missing = [r[2] for r in after if not csq(r)]
if missing:
    raise ValueError(f"Variants without annotations: {missing[:20]}")

full = {r[2]: r for r in after}
if len(full) != 20943:
    raise ValueError("Duplicate variant IDs in full output")

pilot, pilot_header = read_vcf(
    p / "analysis/annotation/pilot/pilot_100.vep.vcf"
)
if len(pilot) != 100 or pilot_header != header:
    raise ValueError("Unexpected pilot size or CSQ schema difference")

for r in pilot:
    if r[2] not in full:
        raise ValueError(f"Pilot variant missing: {r[2]}")
    if sorted(csq(r).split(",")) != sorted(csq(full[r[2]]).split(",")):
        raise ValueError(f"Pilot/full annotation mismatch: {r[2]}")

summary = []
for chrom, gene in [("17", "BRCA1"), ("13", "BRCA2")]:
    rows = [r for r in after if r[0] == chrom]
    summary.append([
        gene, len(rows),
        sum(bool(csq(r)) for r in rows),
        sum(len(csq(r).split(",")) for r in rows)
    ])

path = p / "analysis/annotation/VEP/VEP_annotation_coverage.tsv"
with path.open("w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow([
        "gene_region", "input_variants", "annotated_variants",
        "consequence_records"
    ])
    writer.writerows(summary)

print(path.read_text())
print("PASS: all 20,943 variants retained with unchanged IDs and alleles.")
print("PASS: all variants have consequence annotations.")
print("PASS: annotations agree with the 100-variant pilot.")
print("Consequence records are not counts of unique variants.")
PY

sha256sum "$INPUT" "$OUTPUT" \
    > metadata/VEP116_full_input_output.sha256

echo
echo "FULL VEP ANNOTATION CHECKS PASSED."
echo "Consequence summaries and Excel tables are the next step."
