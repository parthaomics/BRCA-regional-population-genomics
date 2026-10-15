#!/usr/bin/env bash
set -euo pipefail

cd /mnt/c/BRCA_October26
exec > >(tee logs/22_run_FST.log) 2>&1

# Create PLINK population labels for the retained cohort.
python3 - <<'PY'
from pathlib import Path
import csv

p = Path(".")

with (p / "metadata/selected_cohort.tsv").open() as handle:
    metadata = {
        row["sample"]: row
        for row in csv.DictReader(handle, delimiter="\t")
    }

lines = (p / "qc/chr17_primary_qc.psam").read_text().splitlines()
header = lines[0].lstrip("#").split()

fid_col = header.index("FID")
iid_col = header.index("IID")

with (p / "metadata/primary_population_labels.tsv").open("w") as out:
    out.write("#FID\tIID\tPOP\tSUPERPOP\n")
    count = 0
    for line in lines[1:]:
        if not line.strip():
            continue
        fields = line.split()
        fid, iid = fields[fid_col], fields[iid_col]
        row = metadata[iid]
        out.write(
            f"{fid}\t{iid}\t{row['population']}\t"
            f"{row['super_population']}\n"
        )
        count += 1

assert count == 2503
print(f"Population labels saved for {count} samples.")
PY

for GENE in BRCA1 BRCA2; do
    for DATASET in gene flank1Mb flank500kb; do
        INPUT="analysis/regions/${GENE}_${DATASET}"

        # Five super-populations: regional and per-variant estimates.
        OUT="analysis/FST/${GENE}_${DATASET}_5superpop"

        printf '\nFST: %s %s, five super-populations\n' \
            "$GENE" "$DATASET"

        plink2 \
            --pfile "$INPUT" \
            --pheno metadata/primary_population_labels.tsv \
            --pheno-name SUPERPOP \
            --fst SUPERPOP method=wc report-variants \
            --memory 8000 --threads 4 \
            --out "$OUT" \
            > "${OUT}.stdout.txt" 2>&1

        # 26 populations: regional estimates.
        OUT="analysis/FST/${GENE}_${DATASET}_26pop"

        printf 'FST: %s %s, 26 populations\n' "$GENE" "$DATASET"

        plink2 \
            --pfile "$INPUT" \
            --pheno metadata/primary_population_labels.tsv \
            --pheno-name POP \
            --fst POP method=wc \
            --memory 8000 --threads 4 \
            --out "$OUT" \
            > "${OUT}.stdout.txt" 2>&1
    done
done

# Verify the expected number of population comparisons.
python3 - <<'PY'
from pathlib import Path

p = Path("analysis/FST")

for gene in ("BRCA1", "BRCA2"):
    for dataset in ("gene", "flank1Mb", "flank500kb"):
        for resolution, expected in (("5superpop", 10), ("26pop", 325)):
            path = p / f"{gene}_{dataset}_{resolution}.fst.summary"
            assert path.is_file(), f"Missing output: {path}"

            with path.open() as handle:
                rows = [
                    line for line in handle
                    if line.strip() and not line.startswith("#")
                ]

            assert len(rows) == expected, \
                f"Unexpected number of comparisons in {path}: {len(rows)}"

            print(f"PASS: {gene} {dataset} {resolution}: {len(rows)} pairs")

print("\nFST calculations completed.")
print("Statistical uncertainty and sensitivity comparisons remain pending.")
PY
