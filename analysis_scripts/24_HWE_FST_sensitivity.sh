#!/usr/bin/env bash
set -euo pipefail

cd /mnt/c/BRCA_October26
exec > >(tee logs/24_HWE_FST_sensitivity.log) 2>&1

# Build chromosome-specific exclusion lists from the diagnostic reports.
python3 - <<'PY'
from pathlib import Path
import csv

p = Path(".")
excluded = {"17": set(), "13": set()}

with (p / "tables/HWE_flagged_variants.tsv").open() as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        if float(row["P"]) < 1e-6:
            excluded[row["chromosome"]].add(row["variant_ID"])

assert len(excluded["17"]) == 1893
assert len(excluded["13"]) == 1219

for chrom, ids in excluded.items():
    (p / f"metadata/chr{chrom}_HWE_sensitivity_exclude.txt").write_text(
        "".join(vid + "\n" for vid in sorted(ids))
    )
PY

for GENE in BRCA1 BRCA2; do
    if [ "$GENE" = "BRCA1" ]; then CHR=17; else CHR=13; fi

    for DATASET in gene flank1Mb flank500kb; do
        INPUT="analysis/regions/${GENE}_${DATASET}"
        CLEAN="analysis/HWE_sensitivity/${GENE}_${DATASET}"

        plink2 \
            --pfile "$INPUT" \
            --exclude "metadata/chr${CHR}_HWE_sensitivity_exclude.txt" \
            --make-pgen \
            --memory 8000 --threads 4 \
            --out "$CLEAN" \
            > "${CLEAN}.stdout.txt" 2>&1

        for RESOLUTION in 5superpop 26pop; do
            if [ "$RESOLUTION" = "5superpop" ]; then
                LABEL=SUPERPOP
            else
                LABEL=POP
            fi

            OUT="${CLEAN}_${RESOLUTION}"

            printf 'HWE sensitivity FST: %s %s %s\n' \
                "$GENE" "$DATASET" "$RESOLUTION"

            plink2 \
                --pfile "$CLEAN" \
                --pheno metadata/primary_population_labels.tsv \
                --pheno-name "$LABEL" \
                --fst "$LABEL" method=wc \
                --memory 8000 --threads 4 \
                --out "$OUT" \
                > "${OUT}.stdout.txt" 2>&1
        done
    done
done

python3 - <<'PY'
from pathlib import Path
import csv
import math
import statistics

p = Path(".")

expected_counts = {
    ("BRCA1", "gene"): 579,
    ("BRCA1", "flank1Mb"): 9929,
    ("BRCA1", "flank500kb"): 5148,
    ("BRCA2", "gene"): 298,
    ("BRCA2", "flank1Mb"): 10978,
    ("BRCA2", "flank500kb"): 5094,
}

def ids(path):
    lines = path.read_text().splitlines()
    header = lines[0].lstrip("#").split()
    col = header.index("IID")
    return [line.split()[col] for line in lines[1:] if line.strip()]

def read_fst(path):
    result = {}
    with path.open() as handle:
        header = handle.readline().lstrip("#").split()
        assert header == ["POP1", "POP2", "WC_FST"]
        for line in handle:
            if not line.strip():
                continue
            a, b, value = line.split()
            pair = tuple(sorted((a, b)))
            assert pair not in result
            result[pair] = float(value)
            assert math.isfinite(result[pair])
    return result

comparisons = []
summaries = []

for gene in ("BRCA1", "BRCA2"):
    for dataset in ("gene", "flank1Mb", "flank500kb"):
        original = p / f"analysis/regions/{gene}_{dataset}"
        sensitivity = p / f"analysis/HWE_sensitivity/{gene}_{dataset}"

        assert ids(original.with_suffix(".psam")) == \
               ids(sensitivity.with_suffix(".psam"))

        with sensitivity.with_suffix(".pvar").open() as handle:
            count = sum(
                1 for line in handle
                if line.strip() and not line.startswith("#")
            )
        assert count == expected_counts[(gene, dataset)]

        for resolution, expected_pairs in (("5superpop", 10), ("26pop", 325)):
            before = read_fst(
                p / f"analysis/FST/{gene}_{dataset}_{resolution}.fst.summary"
            )
            after = read_fst(
                p / (
                    f"analysis/HWE_sensitivity/"
                    f"{gene}_{dataset}_{resolution}.fst.summary"
                )
            )

            assert before.keys() == after.keys()
            assert len(after) == expected_pairs

            changes = []
            for pair in sorted(before):
                change = after[pair] - before[pair]
                changes.append(abs(change))
                comparisons.append([
                    gene, dataset, resolution, *pair,
                    before[pair], after[pair], change
                ])

            summaries.append([
                gene, dataset, resolution, count,
                statistics.mean(before.values()),
                statistics.mean(after.values()),
                max(changes)
            ])

with (p / "tables/HWE_FST_pairwise_sensitivity.tsv").open(
    "w", newline=""
) as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow([
        "gene", "dataset", "resolution", "POP1", "POP2",
        "primary_FST", "HWE_excluded_FST", "FST_change"
    ])
    writer.writerows(comparisons)

with (p / "tables/HWE_FST_sensitivity_summary.tsv").open(
    "w", newline=""
) as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow([
        "gene", "dataset", "resolution", "retained_variants",
        "primary_mean_pairwise_FST", "HWE_excluded_mean_pairwise_FST",
        "maximum_absolute_pairwise_change"
    ])
    writer.writerows(summaries)

print("\nSENSITIVITY CHECKS PASSED")
print((p / "tables/HWE_FST_sensitivity_summary.tsv").read_text())
print("Primary datasets unchanged. Differences are descriptive.")
PY
