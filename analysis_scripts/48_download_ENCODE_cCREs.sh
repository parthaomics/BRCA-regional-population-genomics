#!/usr/bin/env bash
set -euo pipefail

PROJECT="/mnt/c/BRCA_October26"
DIR="$PROJECT/reference/ENCODE_cCRE_RegistryV4"
BASE="https://downloads.wenglab.org/Registry-V4"

cd "$PROJECT"
mkdir -p "$DIR"
exec > >(tee logs/48_download_ENCODE_cCREs.log) 2>&1

echo "=== Saving source documentation ==="
wget --tries=5 --timeout=90 \
    -O "$DIR/SCREEN_downloads.html" \
    https://screen.wenglab.org/downloads

wget --tries=5 --timeout=90 \
    -O "$DIR/SCREEN_release_history.html" \
    https://screen.wenglab.org/about/versions

echo "=== Downloading GRCh38 class files ==="
printf 'class\tsource_URL\n' > metadata/ENCODE_cCRE_sources.tsv

for CLASS in PLS pELS dELS CA-CTCF CA-H3K4me3 CA-TF CA TF; do
    NAME="GRCh38-cCREs.${CLASS}.bed"

    wget --tries=5 --timeout=120 \
        -O "$DIR/$NAME" "$BASE/$NAME"

    printf '%s\t%s/%s\n' "$CLASS" "$BASE" "$NAME" \
        >> metadata/ENCODE_cCRE_sources.tsv
done

echo "=== Checking BED structure and published counts ==="
python3 - <<'PY'
from pathlib import Path
from collections import Counter
import csv

p = Path("/mnt/c/BRCA_October26")
directory = p / "reference/ENCODE_cCRE_RegistryV4"

# Counts listed on the SCREEN download page.
expected = {
    "PLS": 47532,
    "pELS": 249464,
    "dELS": 1469205,
    "CA-CTCF": 126034,
    "CA-H3K4me3": 79246,
    "CA-TF": 26102,
    "CA": 245985,
    "TF": 105286,
}

summary = []
for category, expected_count in expected.items():
    path = directory / f"GRCh38-cCREs.{category}.bed"
    count = 0
    chrom_counts = Counter()
    examples = []

    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith(
                ("#", "track ", "browser ")
            ):
                continue

            fields = line.rstrip().split("\t")
            if len(fields) < 3:
                raise ValueError(f"Malformed BED row: {path}")

            chrom = fields[0]
            start, end = int(fields[1]), int(fields[2])

            if not chrom.startswith("chr") or not 0 <= start < end:
                raise ValueError(f"Invalid BED coordinates: {path}")

            lengths = {"chr13": 114364328, "chr17": 83257441}
            if chrom in lengths and end > lengths[chrom]:
                raise ValueError(f"Coordinate exceeds GRCh38: {path}")

            count += 1
            chrom_counts[chrom] += 1
            if len(examples) < 2:
                examples.append(line.rstrip())

    if count != expected_count:
        raise ValueError(
            f"{category}: found {count}, expected {expected_count}. "
            "Stop and review the source release before proceeding."
        )

    summary.append([
        category, count, chrom_counts["chr13"], chrom_counts["chr17"]
    ])
    print(f"\n{category}: {count:,} records")
    for example in examples:
        print(example)

report = directory / "cCRE_download_counts.tsv"
with report.open("w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow([
        "cCRE_class", "records", "chr13_records", "chr17_records"
    ])
    writer.writerows(summary)

total = sum(row[1] for row in summary)
if total != 2348854:
    raise ValueError("Unexpected combined record count")

print(f"\nPASS: all eight BED files validated; {total:,} records.")
print("Coordinates are BED: 0-based, end-exclusive.")
print("Variant overlaps have not yet been calculated.")
PY

sha256sum "$DIR"/GRCh38-cCREs.*.bed \
    > metadata/ENCODE_cCRE_downloads.sha256

date -u '+%Y-%m-%dT%H:%M:%SZ' \
    > metadata/ENCODE_cCRE_download_date.txt

echo
echo "ENCODE DOWNLOAD STRUCTURE AND COUNT CHECKS PASSED."
echo "Local SHA256 fingerprints recorded."
