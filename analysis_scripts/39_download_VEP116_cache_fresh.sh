#!/usr/bin/env bash
set -euo pipefail

PROJECT="/mnt/c/BRCA_October26"
DOWNLOADS="$PROJECT/reference/VEP116_fresh/downloads"
NAME="homo_sapiens_vep_116_GRCh38.tar.gz"
ARCHIVE="$DOWNLOADS/$NAME"
URL="https://ftp.ensembl.org/pub/release-116/variation/indexed_vep_cache"

cd "$PROJECT"
exec > >(tee logs/39_download_VEP116_cache_fresh.log) 2>&1

echo "=== Downloading fresh release-116 GRCh38 cache ==="
# A rerun resumes only this new download.
wget --continue --tries=10 --timeout=120 \
    -O "$ARCHIVE" "$URL/$NAME"

echo "=== Checking gzip integrity ==="
gzip -t "$ARCHIVE"

echo "=== Downloading official checksums ==="
wget --tries=5 --timeout=90 \
    -O metadata/VEP116_fresh_CHECKSUMS.txt \
    "$URL/CHECKSUMS"

EXPECTED=$(awk -v name="$NAME" \
    '$3==name {print $1, $2}' \
    metadata/VEP116_fresh_CHECKSUMS.txt)

ACTUAL=$(sum "$ARCHIVE" | awk '{print $1, $2}')

printf 'Expected: %s\nActual:   %s\n' "$EXPECTED" "$ACTUAL"

if [ -z "$EXPECTED" ] || [ "$ACTUAL" != "$EXPECTED" ]; then
    echo "ERROR: checksum mismatch. Do not extract this archive."
    exit 1
fi

sha256sum "$ARCHIVE" \
    > metadata/VEP116_fresh_cache_archive.sha256

printf '%s/%s\n' "$URL" "$NAME" \
    > metadata/VEP116_fresh_cache_source.txt

date -u '+%Y-%m-%dT%H:%M:%SZ' \
    > metadata/VEP116_fresh_cache_verified_date.txt

echo
echo "PASS: fresh cache gzip integrity and official checksum match."
echo "No extraction or annotation performed."
