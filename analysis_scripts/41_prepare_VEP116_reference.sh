#!/usr/bin/env bash
set -euo pipefail

PROJECT="/mnt/c/BRCA_October26"
REFDIR="$PROJECT/reference/VEP116_fresh/fasta"
NAME="Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"
URL="https://ftp.ensembl.org/pub/release-116/fasta/homo_sapiens/dna"

mkdir -p "$REFDIR"
cd "$PROJECT"
exec > >(tee logs/41_prepare_VEP116_reference.log) 2>&1

echo "=== Downloading release-116 GRCh38 reference ==="
wget --continue --tries=10 --timeout=120 \
    -O "$REFDIR/$NAME" "$URL/$NAME"

echo "=== Checking gzip integrity ==="
gzip -t "$REFDIR/$NAME"

echo "=== Checking official checksum ==="
wget --tries=5 --timeout=90 \
    -O metadata/VEP116_fresh_FASTA_CHECKSUMS.txt \
    "$URL/CHECKSUMS"

EXPECTED=$(awk -v name="$NAME" \
    '$3==name {print $1, $2}' \
    metadata/VEP116_fresh_FASTA_CHECKSUMS.txt)

ACTUAL=$(sum "$REFDIR/$NAME" | awk '{print $1, $2}')

printf 'Expected: %s\nActual:   %s\n' "$EXPECTED" "$ACTUAL"

if [ -z "$EXPECTED" ] || [ "$ACTUAL" != "$EXPECTED" ]; then
    echo "ERROR: reference checksum mismatch."
    exit 1
fi

echo "=== Decompressing verified reference ==="
FASTA="$REFDIR/${NAME%.gz}"
gzip -dc "$REFDIR/$NAME" > "$FASTA"

echo "=== Indexing reference ==="
samtools faidx "$FASTA"

echo "=== Checking chromosome lengths ==="
awk '$1=="13" || $1=="17" {print $1, $2}' "$FASTA.fai"

awk '
    $1=="13" {found13=1; if($2!=114364328) bad=1}
    $1=="17" {found17=1; if($2!=83257441) bad=1}
    END {exit(bad || !found13 || !found17)}
' "$FASTA.fai"

printf '%s\n' "$FASTA" \
    > metadata/VEP116_fresh_reference_path.txt

printf '%s/%s\n' "$URL" "$NAME" \
    > metadata/VEP116_fresh_reference_source.txt

sha256sum "$REFDIR/$NAME" "$FASTA" \
    > metadata/VEP116_fresh_reference.sha256

echo
echo "REFERENCE CHECKS PASSED."
echo "Chromosome 13 and 17 lengths match GRCh38."
echo "No annotation performed."
