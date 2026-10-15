#!/usr/bin/env bash
set -euo pipefail

cd /mnt/c/BRCA_October26
exec > >(tee logs/05_run_QC.log) 2>&1

# Measure sample missingness before variant filtering.
for CHR in 17 13; do
    plink2 \
        --pfile "qc/chr${CHR}_raw" \
        --missing sample-only \
        --memory 8000 --threads 4 \
        --out "qc/chr${CHR}_missingness"
done

# Keep individuals passing the threshold on BOTH chromosomes.
python3 - <<'PY'
from pathlib import Path

passing = []
all_ids = []
report = []

for chrom in (17, 13):
    path = Path(f"qc/chr{chrom}_missingness.smiss")
    lines = path.read_text().splitlines()
    header = lines[0].lstrip("#").split()
    records = [dict(zip(header, line.split()))
               for line in lines[1:] if line.strip()]

    ids = {(r["FID"], r["IID"]) for r in records}
    assert len(ids) == len(records) == 2504
    good = {(r["FID"], r["IID"]) for r in records
            if float(r["F_MISS"]) <= 0.05}

    all_ids.append(ids)
    passing.append(good)
    report.append((chrom, len(ids), len(ids - good)))

assert all_ids[0] == all_ids[1], "Chromosome sample IDs differ"
keep = passing[0] & passing[1]
assert keep, "No samples passed"

with Path("metadata/QC_keep_samples.txt").open("w") as out:
    for fid, iid in sorted(keep):
        out.write(f"{fid}\t{iid}\n")

with Path("tables/QC_sample_summary.tsv").open("w") as out:
    out.write("chromosome\tinput_samples\tfailed_missingness\n")
    for chrom, total, failed in report:
        out.write(f"{chrom}\t{total}\t{failed}\n")

print(f"\nSamples passing both chromosomes: {len(keep)}")
print(f"Samples excluded: {2504-len(keep)}")
PY

# Separate variant missingness and MAF filtering for clear counts.
for CHR in 17 13; do
    plink2 \
        --pfile "qc/chr${CHR}_raw" \
        --keep metadata/QC_keep_samples.txt \
        --geno 0.05 \
        --make-pgen \
        --memory 8000 --threads 4 \
        --out "qc/chr${CHR}_missingness_pass"

    plink2 \
        --pfile "qc/chr${CHR}_missingness_pass" \
        --maf 0.01 \
        --make-pgen \
        --memory 8000 --threads 4 \
        --out "qc/chr${CHR}_qc"
done

# Save actual dataset counts.
python3 - <<'PY'
from pathlib import Path

def count_data_rows(path):
    with path.open() as handle:
        return sum(1 for line in handle
                   if line.strip() and not line.startswith("#"))

with Path("tables/QC_dataset_counts.tsv").open("w") as out:
    out.write("chromosome\tstage\tsamples\tvariants\n")
    for chrom in (17, 13):
        for stage in ("raw", "missingness_pass", "qc"):
            prefix = Path(f"qc/chr{chrom}_{stage}")
            with prefix.with_suffix(".psam").open() as handle:
                samples = sum(1 for line in handle if line.strip()) - 1
            variants = count_data_rows(prefix.with_suffix(".pvar"))
            assert samples > 0 and variants > 0
            out.write(f"{chrom}\t{stage}\t{samples}\t{variants}\n")

print("\nQC dataset counts:")
print(Path("tables/QC_dataset_counts.tsv").read_text())
PY

echo "QC COMPLETE — relatedness review and gene extraction remain pending."
