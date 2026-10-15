#!/usr/bin/env bash
set -euo pipefail

PROJECT="/mnt/c/BRCA_October26"
CACHE="$PROJECT/reference/VEP116_fresh"
ARCHIVE="$CACHE/downloads/homo_sapiens_vep_116_GRCh38.tar.gz"

cd "$PROJECT"
exec > >(tee logs/40_extract_VEP116_cache.log) 2>&1

echo "=== Checking archive against its saved SHA256 fingerprint ==="
sha256sum -c metadata/VEP116_fresh_cache_archive.sha256

echo "=== Extracting verified cache ==="
tar -xzf "$ARCHIVE" -C "$CACHE"

echo "=== Checking cache metadata ==="
INFO="$CACHE/homo_sapiens/116_GRCh38/info.txt"
test -s "$INFO"
cat "$INFO"

echo
echo "=== Checking chromosome cache directories ==="
for CHR in 13 17; do
    DIR="$CACHE/homo_sapiens/116_GRCh38/$CHR"
    test -d "$DIR"

    COUNT=$(find "$DIR" -maxdepth 1 -type f | wc -l)
    if [ "$COUNT" -eq 0 ]; then
        echo "ERROR: chromosome $CHR cache directory is empty."
        exit 1
    fi
    printf 'Chromosome %s: %s cache files\n' "$CHR" "$COUNT"
done

echo
echo "=== Extracted cache size ==="
du -sh "$CACHE/homo_sapiens/116_GRCh38"

echo
echo "CACHE EXTRACTION CHECKS PASSED."
echo "Reference FASTA installation and annotation remain pending."
