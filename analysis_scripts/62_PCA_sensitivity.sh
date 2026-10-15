#!/usr/bin/env bash
set -euo pipefail

cd /mnt/c/BRCA_October26
mkdir -p analysis/PCA/sensitivity logs
exec > >(tee logs/62_PCA_sensitivity.log) 2>&1

# Preserve the existing PCA outputs.
# New outputs are written to a separate sensitivity folder.

for DATASET in gene flank1Mb; do
    for LOCUS in combined BRCA1 BRCA2; do

        if [ "$LOCUS" = "combined" ]; then
            INPUT="analysis/PCA/combined_${DATASET}"
        else
            INPUT="analysis/regions/${LOCUS}_${DATASET}"
        fi

        OUT="analysis/PCA/sensitivity/${LOCUS}_${DATASET}_500kb"

        printf '\n=== %s %s: 500-kb LD pruning ===\n' \
            "$LOCUS" "$DATASET"

        plink2 \
            --pfile "$INPUT" \
            --indep-pairwise 500kb 1 0.2 \
            --threads 4 --memory 8000 \
            --out "$OUT"

        RETAINED=$(wc -l < "${OUT}.prune.in")

        if [ "$RETAINED" -lt 10 ]; then
            echo "ERROR: fewer than ten retained markers."
            echo "Review this dataset before attempting ten-PC PCA."
            exit 1
        fi

        plink2 \
            --pfile "$INPUT" \
            --extract "${OUT}.prune.in" \
            --make-pgen \
            --threads 4 --memory 8000 \
            --out "${OUT}_pruned"

        plink2 \
            --pfile "${OUT}_pruned" \
            --pca 10 \
            --threads 4 --memory 8000 \
            --out "${OUT}_PCA"
    done
done

python3 - <<'PY'
from pathlib import Path
import csv
import math

p = Path("/mnt/c/BRCA_October26")
outdir = p / "analysis/PCA/sensitivity"

def read_table(path, prefix):
    with path.open() as handle:
        for line in handle:
            if line.startswith(prefix):
                header = line.split()
                break
        else:
            raise ValueError(f"Missing header: {path}")

        rows = []
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) != len(header):
                raise ValueError(f"Unexpected column count: {path}")
            rows.append(dict(zip(header, fields)))
        return rows

def sample_keys(rows):
    return [
        (r.get("#FID", r.get("FID", "0")), r["IID"])
        for r in rows
    ]

def variant_key(row):
    return (
        row["#CHROM"], row["POS"], row["ID"],
        row["REF"], row["ALT"]
    )

summary = []

for dataset in ("gene", "flank1Mb"):
    for locus in ("combined", "BRCA1", "BRCA2"):
        if locus == "combined":
            source = p / f"analysis/PCA/combined_{dataset}"
        else:
            source = p / f"analysis/regions/{locus}_{dataset}"

        base = outdir / f"{locus}_{dataset}_500kb"

        original = read_table(Path(str(source) + ".pvar"), "#CHROM")
        pruned = read_table(Path(str(base) + "_pruned.pvar"), "#CHROM")
        source_samples = read_table(
            Path(str(source) + ".psam"), "#"
        )
        pruned_samples = read_table(
            Path(str(base) + "_pruned.psam"), "#"
        )
        pcs = read_table(Path(str(base) + "_PCA.eigenvec"), "#")

        retained = set(
            Path(str(base) + ".prune.in").read_text().split()
        )
        excluded = set(
            Path(str(base) + ".prune.out").read_text().split()
        )
        source_ids = {r["ID"] for r in original}

        if len(source_ids) != len(original):
            raise ValueError("Duplicate source variant IDs")
        if retained & excluded or retained | excluded != source_ids:
            raise ValueError("Pruning lists do not partition input variants")
        if {r["ID"] for r in pruned} != retained:
            raise ValueError("Pruned dataset does not match retained IDs")
        if len(pruned) != len(retained):
            raise ValueError("Duplicate pruned variant IDs")

        original_keys = {variant_key(r) for r in original}
        if not {variant_key(r) for r in pruned}.issubset(original_keys):
            raise ValueError("Pruned variant coordinates or alleles changed")

        expected_samples = sample_keys(source_samples)
        if len(expected_samples) != 2503:
            raise ValueError("Unexpected source sample count")
        if sample_keys(pruned_samples) != expected_samples:
            raise ValueError("Pruned sample identities or order changed")
        if sample_keys(pcs) != expected_samples:
            raise ValueError("PCA sample identities or order changed")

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
            raise ValueError("Invalid eigenvalue")
        if any(a < b for a, b in zip(eigenvalues, eigenvalues[1:])):
            raise ValueError("Eigenvalues are not descending")

        brca1 = sum(r["#CHROM"] == "17" for r in pruned)
        brca2 = sum(r["#CHROM"] == "13" for r in pruned)

        summary.append([
            locus, dataset, 2503, len(original), len(pruned),
            brca1, brca2, 500000, 1, 0.2, 10
        ])

        print(
            f"PASS: {locus} {dataset}: "
            f"{len(pruned):,} retained markers; "
            f"BRCA1={brca1:,}; BRCA2={brca2:,}; "
            "2,503 samples; ten finite PCs"
        )

path = outdir / "PCA_sensitivity_summary.tsv"
with path.open("w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow([
        "locus", "dataset", "samples", "input_variants",
        "retained_variants", "BRCA1_retained", "BRCA2_retained",
        "pruning_window_bp", "pruning_step_variants",
        "pruning_r2_threshold", "principal_components"
    ])
    writer.writerows(summary)

print("\nPCA SENSITIVITY OUTPUT CHECKS PASSED.")
print(f"Summary saved: {path}")
print("Original 50-variant-window PCA outputs preserved.")
print("Plots and comparison of PCA patterns remain pending.")
print("No machine-learning training or test-set evaluation performed.")
PY

