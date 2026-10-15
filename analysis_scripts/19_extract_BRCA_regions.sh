#!/usr/bin/env bash
set -euo pipefail

cd /mnt/c/BRCA_October26
exec > >(tee logs/19_extract_BRCA_regions.log) 2>&1

WINDOWS="metadata/BRCA_window_definitions.tsv"
test -s "$WINDOWS"

# Extract each interval from the datasets WITHOUT HWE exclusions.
while IFS=$'\t' read -r GENE CHR DATASET START END REST; do
    [ "$GENE" = "gene" ] && continue

    printf '\nExtracting %s %s: chromosome %s, %s–%s\n' \
        "$GENE" "$DATASET" "$CHR" "$START" "$END"

    plink2 \
        --pfile "qc/chr${CHR}_primary_qc" \
        --chr "$CHR" \
        --from-bp "$START" \
        --to-bp "$END" \
        --make-pgen \
        --memory 8000 --threads 4 \
        --out "analysis/regions/${GENE}_${DATASET}"

done < "$WINDOWS"

# Verify extracted counts and sample identities.
python3 - <<'PY'
from pathlib import Path
import csv

p = Path(".")

expected = {
    ("BRCA1", "gene"): 579,
    ("BRCA1", "flank1Mb"): 9954,
    ("BRCA1", "flank500kb"): 5171,
    ("BRCA2", "gene"): 298,
    ("BRCA2", "flank1Mb"): 10989,
    ("BRCA2", "flank500kb"): 5105,
}

def sample_ids(path):
    lines = path.read_text().splitlines()
    header = lines[0].lstrip("#").split()
    col = header.index("IID")
    return [line.split()[col] for line in lines[1:] if line.strip()]

with (p / "metadata/BRCA_window_definitions.tsv").open() as handle:
    windows = list(csv.DictReader(handle, delimiter="\t"))

assert len(windows) == 6

output = p / "tables/BRCA_region_dataset_counts.tsv"
with output.open("w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow([
        "gene", "dataset", "chromosome", "start", "end",
        "samples", "variants"
    ])

    for w in windows:
        gene, dataset, chrom = w["gene"], w["dataset"], w["chromosome"]
        prefix = p / f"analysis/regions/{gene}_{dataset}"
        ids = sample_ids(prefix.with_suffix(".psam"))
        source_ids = sample_ids(p / f"qc/chr{chrom}_primary_qc.psam")

        assert ids == source_ids, f"Sample mismatch: {prefix}"
        assert len(ids) == 2503

        count = 0
        with prefix.with_suffix(".pvar").open() as variants:
            for line in variants:
                if line.startswith("#") or not line.strip():
                    continue
                fields = line.rstrip().split("\t")
                pos = int(fields[1])
                assert int(w["start"]) <= pos <= int(w["end"])
                count += 1

        assert count == expected[(gene, dataset)], \
            f"Unexpected count for {gene} {dataset}: {count}"

        writer.writerow([
            gene, dataset, chrom, w["start"], w["end"],
            len(ids), count
        ])

print("\nEXTRACTION CHECKS PASSED")
print(output.read_text())
print("HWE flags retained; chromosome QC inputs unchanged.")
PY
