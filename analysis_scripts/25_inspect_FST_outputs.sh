#!/usr/bin/env bash
set -euo pipefail

cd /mnt/c/BRCA_October26
exec > >(tee logs/25_inspect_FST_outputs.log) 2>&1

echo "=== PLINK2 FST options ==="
plink2 --help fst

echo
echo "=== Available FST files and sizes ==="
find analysis/FST -maxdepth 1 -type f \
    -name '*.fst*' -printf '%f\t%s bytes\n' | sort

for PREFIX in BRCA1_gene_5superpop BRCA1_flank1Mb_5superpop; do
    echo
    printf '=== %s: summary ===\n' "$PREFIX"
    head -n 6 "analysis/FST/${PREFIX}.fst.summary"

    FOUND=0
    while IFS= read -r FILE; do
        FOUND=1
        printf '\n=== Per-variant example: %s ===\n' "$FILE"

        case "$FILE" in
            *.gz)
                python3 - "$FILE" <<'PY'
import gzip
import sys

with gzip.open(sys.argv[1], "rt") as handle:
    for _ in range(6):
        line = handle.readline()
        if not line:
            break
        print(line.rstrip())
PY
                ;;
            *.zst)
                echo "Zstandard-compressed file; checking decompressor."
                if command -v zstd >/dev/null 2>&1; then
                    zstd -dc "$FILE" |
                        awk 'NR <= 6 {print} NR == 6 {exit}'
                else
                    echo "zstd is unavailable; header not displayed."
                fi
                ;;
            *)
                head -n 6 "$FILE"
                ;;
        esac
        break
    done < <(
        find analysis/FST -maxdepth 1 -type f \
            -name "${PREFIX}*.fst.var*" | sort
    )

    if [ "$FOUND" -eq 0 ]; then
        echo "No matching per-variant file found."
    fi
done

echo
echo "INSPECTION COMPLETE — no datasets changed."
