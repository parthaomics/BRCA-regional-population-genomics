#!/usr/bin/env bash
set -euo pipefail

cd /mnt/c/BRCA_October26
exec > >(tee logs/20_population_frequencies.log) 2>&1

# Five super-populations plus 26 individual populations.
{
    printf '%s\n' AFR EUR EAS SAS AMR
    cat metadata/26_population_names.txt
} > metadata/frequency_group_names.txt

for GENE in BRCA1 BRCA2; do
    for DATASET in gene flank1Mb flank500kb; do
        PREFIX="analysis/regions/${GENE}_${DATASET}"

        while read -r POP; do
            OUT="analysis/frequencies/${GENE}_${DATASET}_${POP}"

            printf 'Calculating frequencies: %s %s %s\n' \
                "$GENE" "$DATASET" "$POP"

            plink2 \
                --pfile "$PREFIX" \
                --keep "metadata/keep/${POP}.txt" \
                --freq \
                --memory 8000 --threads 4 \
                --out "$OUT" \
                > "${OUT}.stdout.txt" 2>&1
        done < metadata/frequency_group_names.txt
    done
done

# Verify report sizes, variant identities, and observed allele counts.
python3 - <<'PY'
from pathlib import Path

p = Path(".")
groups = (p / "metadata/frequency_group_names.txt").read_text().splitlines()
assert len(groups) == len(set(groups)) == 31

def read_table(path):
    with path.open() as handle:
        header = None
        for line in handle:
            if line.startswith("##") or not line.strip():
                continue
            if header is None:
                header = line.lstrip("#").split()
                continue
            yield dict(zip(header, line.split()))

reports = 0
for gene in ("BRCA1", "BRCA2"):
    for dataset in ("gene", "flank1Mb", "flank500kb"):
        pvar = p / f"analysis/regions/{gene}_{dataset}.pvar"
        variants = {
            r["ID"]: (r["REF"], r["ALT"])
            for r in read_table(pvar)
        }

        for group in groups:
            path = p / f"analysis/frequencies/{gene}_{dataset}_{group}.afreq"
            rows = list(read_table(path))
            ids = [r["ID"] for r in rows]

            assert len(ids) == len(set(ids)) == len(variants), \
                f"Count or duplicate-ID problem: {path}"
            assert set(ids) == set(variants), f"Variant mismatch: {path}"

            for r in rows:
                assert (r["REF"], r["ALT"]) == variants[r["ID"]], \
                    f"Allele mismatch: {path}, {r['ID']}"
                assert int(r["OBS_CT"]) > 0, \
                    f"No observed alleles: {path}, {r['ID']}"
                frequency = float(r["ALT_FREQS"])
                assert 0 <= frequency <= 1

            reports += 1

print(f"\nFREQUENCY CHECKS PASSED: {reports} reports.")
print("Variant IDs and REF/ALT labels match the extracted datasets.")
print("All reported frequencies are valid and have observed allele counts.")
PY
