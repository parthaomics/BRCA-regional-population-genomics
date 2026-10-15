#!/usr/bin/env bash
set -euo pipefail

cd /mnt/c/BRCA_October26
mkdir -p analysis/PCA logs metadata
exec > >(tee logs/61_run_regional_PCA.log) 2>&1

# Verify that the inputs have not changed since step 60.
sha256sum -c metadata/60_PCA_ML_inputs.sha256

plink2 --version > metadata/61_PLINK_version.txt

for DATASET in gene flank1Mb; do
    PREFIX="analysis/PCA/combined_${DATASET}"

    printf '\n=== Combining BRCA1 and BRCA2: %s ===\n' "$DATASET"

    # Inputs occupy different chromosomes.
    # Preserve distinct allele-defined records at shared positions.
    plink2 \
        --pfile "analysis/regions/BRCA2_${DATASET}" \
        --pmerge "analysis/regions/BRCA1_${DATASET}" \
        --multiallelics-already-joined \
        --make-pgen \
        --threads 4 --memory 8000 \
        --out "$PREFIX"

    # Check identities, sample membership and counts before proceeding.
    python3 - "$DATASET" <<'PY'
import sys
from pathlib import Path

p = Path("/mnt/c/BRCA_October26")
dataset = sys.argv[1]

def read(path, prefix):
    with path.open() as handle:
        for line in handle:
            if line.startswith(prefix):
                header = line.split()
                break
        else:
            raise ValueError(f"Missing header: {path}")
        return [
            dict(zip(header, line.split()))
            for line in handle
            if line.strip() and not line.startswith("#")
        ]

def variants(path):
    return {
        (r["#CHROM"], r["POS"], r["ID"], r["REF"], r["ALT"])
        for r in read(path, "#CHROM")
    }

def samples(path):
    return {
        (r.get("#FID", r.get("FID", "0")), r["IID"])
        for r in read(path, "#")
    }

combined = p / f"analysis/PCA/combined_{dataset}"
expected_variants = set()
expected_samples = None

for gene in ("BRCA1", "BRCA2"):
    source = p / f"analysis/regions/{gene}_{dataset}"
    expected_variants |= variants(Path(str(source) + ".pvar"))
    current_samples = samples(Path(str(source) + ".psam"))
    if expected_samples is None:
        expected_samples = current_samples
    elif current_samples != expected_samples:
        raise ValueError("Source sample sets differ")

rows = read(Path(str(combined) + ".pvar"), "#CHROM")
actual = variants(Path(str(combined) + ".pvar"))
if len(rows) != len(actual) or actual != expected_variants:
    raise ValueError("Merged variants differ from source union")

sample_rows = read(Path(str(combined) + ".psam"), "#")
actual_samples = samples(Path(str(combined) + ".psam"))
if len(sample_rows) != 2503 or actual_samples != expected_samples:
    raise ValueError("Merged samples differ from source inputs")

expected_count = 877 if dataset == "gene" else 20943
if len(rows) != expected_count:
    raise ValueError("Unexpected merged variant count")

print(f"PASS: merged {dataset}: 2,503 samples; "
      f"{len(rows):,} variants; all allele identities preserved")
PY

    printf '\n=== LD pruning: %s ===\n' "$DATASET"

    plink2 \
        --pfile "$PREFIX" \
        --indep-pairwise 50 5 0.2 \
        --threads 4 --memory 8000 \
        --out "${PREFIX}_LD"

    RETAINED=$(wc -l < "${PREFIX}_LD.prune.in")
    if [ "$RETAINED" -lt 10 ]; then
        echo "ERROR: fewer than ten retained markers; PCA needs review."
        exit 1
    fi

    plink2 \
        --pfile "$PREFIX" \
        --extract "${PREFIX}_LD.prune.in" \
        --make-pgen \
        --threads 4 --memory 8000 \
        --out "${PREFIX}_pruned"

    # This reads the merged genotypes and records allele counts.
    plink2 \
        --pfile "${PREFIX}_pruned" \
        --freq counts \
        --threads 4 --memory 8000 \
        --out "${PREFIX}_pruned"

    printf '\n=== Exact PCA: %s ===\n' "$DATASET"

    plink2 \
        --pfile "${PREFIX}_pruned" \
        --pca 10 \
        --threads 4 --memory 8000 \
        --out "${PREFIX}_PCA"
done

python3 - <<'PY'
from pathlib import Path
import csv
import math

p = Path("/mnt/c/BRCA_October26")

def read(path, prefix):
    with path.open() as handle:
        for line in handle:
            if line.startswith(prefix):
                header = line.split()
                break
        else:
            raise ValueError(f"Missing header: {path}")
        return [
            dict(zip(header, line.split()))
            for line in handle
            if line.strip() and not line.startswith("#")
        ]

summary = []
marker_rows = []

for dataset, expected in (("gene", 877), ("flank1Mb", 20943)):
    base = p / f"analysis/PCA/combined_{dataset}"

    original = read(Path(str(base) + ".pvar"), "#CHROM")
    pruned = read(Path(str(base) + "_pruned.pvar"), "#CHROM")
    pcs = read(Path(str(base) + "_PCA.eigenvec"), "#")

    original_ids = {r["ID"] for r in original}
    pruned_ids = {r["ID"] for r in pruned}

    retained = set(
        Path(str(base) + "_LD.prune.in").read_text().split()
    )
    excluded = set(
        Path(str(base) + "_LD.prune.out").read_text().split()
    )

    if len(original) != expected:
        raise ValueError("Unexpected combined inventory")
    if retained & excluded or retained | excluded != original_ids:
        raise ValueError("Pruning lists do not partition the inventory")
    if pruned_ids != retained or len(pruned) != len(retained):
        raise ValueError("Pruned dataset does not match retained list")

    psam = read(Path(str(base) + "_pruned.psam"), "#")
    expected_iids = {r["IID"] for r in psam}
    if len(pcs) != 2503 or {r["IID"] for r in pcs} != expected_iids:
        raise ValueError("PCA sample identities do not match")

    for row in pcs:
        for k in range(1, 11):
            if not math.isfinite(float(row[f"PC{k}"])):
                raise ValueError("Non-finite PCA coordinate")

    eigenvalues = [
        float(v) for v in
        Path(str(base) + "_PCA.eigenval").read_text().split()
    ]
    if len(eigenvalues) != 10:
        raise ValueError("Expected ten eigenvalues")
    if any(not math.isfinite(v) or v <= 0 for v in eigenvalues):
        raise ValueError("Invalid eigenvalues")
    if any(a < b for a, b in zip(eigenvalues, eigenvalues[1:])):
        raise ValueError("Eigenvalues are not in descending order")

    counts = {
        chrom: sum(r["#CHROM"] == chrom for r in pruned)
        for chrom in ("13", "17")
    }

    summary.append([
        dataset, 2503, expected, len(retained), len(excluded),
        counts["17"], counts["13"], 10
    ])

    for row in original:
        marker_rows.append([
            dataset, row["#CHROM"], row["POS"], row["ID"],
            row["REF"], row["ALT"],
            "retained" if row["ID"] in retained else "pruned_out"
        ])

    print(f"PASS: {dataset}: {len(retained):,} retained markers; "
          f"BRCA1={counts['17']:,}; BRCA2={counts['13']:,}; "
          "2,503 PCA samples; ten finite PCs")

with (p / "analysis/PCA/PCA_run_summary.tsv").open(
    "w", newline=""
) as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow([
        "dataset", "samples", "input_variants", "retained_variants",
        "excluded_variants", "BRCA1_retained", "BRCA2_retained",
        "principal_components"
    ])
    writer.writerows(summary)

with (p / "analysis/PCA/PCA_marker_status.tsv").open(
    "w", newline=""
) as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow([
        "dataset", "chromosome", "position", "variant_ID",
        "REF", "ALT", "pruning_status"
    ])
    writer.writerows(marker_rows)

print("\nPCA OUTPUT CHECKS PASSED.")
print("Plots, pruning sensitivity and biological interpretation remain pending.")
print("Machine-learning family grouping and data splitting remain pending.")
print("The first ten eigenvalues alone do not give total variance explained.")
PY

