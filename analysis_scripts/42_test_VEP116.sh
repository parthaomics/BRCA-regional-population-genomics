#!/usr/bin/env bash
set -euo pipefail

PROJECT="/mnt/c/BRCA_October26"
CACHE="$PROJECT/reference/VEP116_fresh"
VEP="$PROJECT/software/ensembl-vep-116-fresh/vep"
INPUT="$PROJECT/analysis/annotation/input/BRCA_regions_GRCh38_annotation.vcf"
TESTDIR="$PROJECT/analysis/annotation/pilot"

cd "$PROJECT"
mkdir -p "$TESTDIR"
exec > >(tee logs/42_test_VEP116.log) 2>&1

REF=$(cat metadata/VEP116_fresh_reference_path.txt)
test -s "$REF"
test -s "$REF.fai"
test -s "$INPUT"
test -s "$CACHE/homo_sapiens/116_GRCh38/info.txt"

echo "=== Checking all input REF alleles ==="
# Stop on a mismatch; discard the check output.
# The annotation input itself is not modified.
bcftools norm -f "$REF" -c e -Ou \
    -o /dev/null "$INPUT"

echo "=== Preparing 100 pilot variants ==="
python3 - <<'PY'
from pathlib import Path
from collections import defaultdict

p = Path("/mnt/c/BRCA_October26")
source = p / "analysis/annotation/input/BRCA_regions_GRCh38_annotation.vcf"
target = p / "analysis/annotation/pilot/pilot_100.vcf"

headers = []
groups = defaultdict(list)

with source.open() as handle:
    for line in handle:
        if line.startswith("#"):
            headers.append(line)
            continue
        fields = line.rstrip().split("\t")
        kind = (
            "SNP" if len(fields[3]) == len(fields[4]) == 1
            else "indel_or_complex"
        )
        groups[(fields[0], kind)].append(line)

selected = []
for chrom in ("13", "17"):
    for kind in ("SNP", "indel_or_complex"):
        rows = groups[(chrom, kind)]
        if len(rows) < 25:
            raise ValueError(f"Insufficient pilot records: {chrom}, {kind}")
        # Select 25 records distributed across each group.
        selected.extend(
            rows[i * (len(rows) - 1) // 24] for i in range(25)
        )
        print(f"Chromosome {chrom}: 25 {kind} records")

selected.sort(key=lambda line: (
    int(line.split("\t")[0]), int(line.split("\t")[1]),
    line.split("\t")[3], line.split("\t")[4]
))

with target.open("w") as handle:
    handle.writelines(headers)
    handle.writelines(selected)

print("Pilot input: 100 variants.")
PY

echo "=== Running offline VEP pilot ==="
perl "$VEP" \
    --input_file "$TESTDIR/pilot_100.vcf" \
    --output_file "$TESTDIR/pilot_100.vep.vcf" \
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

echo "=== Verifying pilot output ==="
python3 - <<'PY'
from pathlib import Path

p = Path("/mnt/c/BRCA_October26/analysis/annotation/pilot")

def records(path):
    result = []
    with path.open() as handle:
        for line in handle:
            if not line.startswith("#"):
                result.append(line.rstrip().split("\t"))
    return result

before = records(p / "pilot_100.vcf")
after = records(p / "pilot_100.vep.vcf")

if len(before) != 100 or len(after) != 100:
    raise ValueError(
        f"Unexpected counts: input={len(before)}, output={len(after)}"
    )

if [r[:5] for r in before] != [r[:5] for r in after]:
    raise ValueError("Variant coordinates, IDs or alleles changed")

missing = []
annotations = 0
for row in after:
    info = dict(
        item.split("=", 1)
        for item in row[7].split(";") if "=" in item
    )
    csq = info.get("CSQ", "")
    if not csq:
        missing.append(row[2])
    else:
        annotations += len(csq.split(","))

if missing:
    raise ValueError(f"Variants without consequence records: {missing}")

print("PASS: all 100 input variants retained with unchanged IDs and alleles.")
print("PASS: all 100 variants have VEP consequence records.")
print(f"Consequence records, including transcript/other features: {annotations}")
print("Full annotation has not started.")
PY

echo
echo "VEP PILOT CHECKS PASSED."
