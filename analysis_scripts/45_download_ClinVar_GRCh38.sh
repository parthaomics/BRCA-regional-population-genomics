#!/usr/bin/env bash
set -euo pipefail

PROJECT="/mnt/c/BRCA_October26"
DIR="$PROJECT/reference/ClinVar_GRCh38"
URL="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38"

mkdir -p "$DIR"
cd "$PROJECT"
exec > >(tee logs/45_download_ClinVar_GRCh38.log) 2>&1

echo "=== Downloading ClinVar GRCh38 ==="
wget --tries=5 --timeout=120 \
    -O "$DIR/clinvar.vcf.gz" \
    "$URL/clinvar.vcf.gz"

wget --tries=5 --timeout=90 \
    -O "$DIR/clinvar.vcf.gz.md5" \
    "$URL/clinvar.vcf.gz.md5"

echo "=== Checking gzip integrity ==="
gzip -t "$DIR/clinvar.vcf.gz"

echo "=== Checking official MD5 ==="
EXPECTED=$(awk 'NR==1 {print $1}' "$DIR/clinvar.vcf.gz.md5")
ACTUAL=$(md5sum "$DIR/clinvar.vcf.gz" | awk '{print $1}')

printf 'Expected: %s\nActual:   %s\n' "$EXPECTED" "$ACTUAL"

if [ -z "$EXPECTED" ] || [ "$EXPECTED" != "$ACTUAL" ]; then
    echo "ERROR: MD5 mismatch. Do not use this download."
    exit 1
fi

echo "=== Creating a local index ==="
bcftools index -f -t "$DIR/clinvar.vcf.gz"

bcftools view -h "$DIR/clinvar.vcf.gz" \
    > metadata/ClinVar_GRCh38_header.txt

sha256sum "$DIR/clinvar.vcf.gz" \
    > metadata/ClinVar_GRCh38_download.sha256

date -u '+%Y-%m-%dT%H:%M:%SZ' \
    > metadata/ClinVar_GRCh38_download_date.txt

printf '%s/clinvar.vcf.gz\n' "$URL" \
    > metadata/ClinVar_GRCh38_source.txt

echo "=== Release and reference information ==="
grep -Ei '^##(fileDate|reference|source)' \
    metadata/ClinVar_GRCh38_header.txt || true

echo
echo "CLINVAR DOWNLOAD CHECKS PASSED."
echo "Variant matching has not yet been performed."
