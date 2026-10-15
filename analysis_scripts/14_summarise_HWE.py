from pathlib import Path
import csv

p = Path("/mnt/c/BRCA_October26")
pops = (p / "metadata/26_population_names.txt").read_text().splitlines()
threshold = 1e-6

summary_path = p / "tables/HWE_population_summary.tsv"
flags_path = p / "tables/HWE_flagged_variants.tsv"

with summary_path.open("w", newline="") as summary_file, \
     flags_path.open("w", newline="") as flags_file:

    summary = csv.writer(summary_file, delimiter="\t")
    flags = csv.writer(flags_file, delimiter="\t")

    summary.writerow([
        "chromosome", "population", "records", "polymorphic_records",
        "P_below_1e-6", "heterozygote_excess", "heterozygote_deficit"
    ])
    flags.writerow([
        "chromosome", "population", "variant_ID",
        "P", "observed_heterozygosity", "expected_heterozygosity",
        "direction"
    ])

    for chrom in (17, 13):
        for pop in pops:
            path = p / f"analysis/HWE/chr{chrom}_{pop}.hardy"
            if not path.is_file():
                raise RuntimeError(f"Missing report: {path}")

            total = polymorphic = flagged = excess = deficit = 0

            with path.open() as handle:
                header = handle.readline().lstrip("#").split()
                required = [
                    "ID", "HOM_A1_CT", "HET_A1_CT", "TWO_AX_CT",
                    "O(HET_A1)", "E(HET_A1)", "P"
                ]
                assert all(x in header for x in required), \
                    f"Unexpected columns in {path}"

                for line in handle:
                    if not line.strip():
                        continue
                    row = dict(zip(header, line.split()))
                    total += 1

                    hom_a = int(row["HOM_A1_CT"])
                    het = int(row["HET_A1_CT"])
                    hom_b = int(row["TWO_AX_CT"])

                    if 2 * hom_a + het == 0 or 2 * hom_b + het == 0:
                        continue
                    polymorphic += 1

                    if row["P"] in ("NA", "nan", "."):
                        continue

                    pv = float(row["P"])
                    if pv >= threshold:
                        continue

                    observed = float(row["O(HET_A1)"])
                    expected = float(row["E(HET_A1)"])
                    direction = (
                        "excess" if observed > expected
                        else "deficit" if observed < expected
                        else "equal"
                    )

                    flagged += 1
                    excess += direction == "excess"
                    deficit += direction == "deficit"

                    flags.writerow([
                        chrom, pop, row["ID"], row["P"],
                        observed, expected, direction
                    ])

            summary.writerow([
                chrom, pop, total, polymorphic,
                flagged, excess, deficit
            ])

print(summary_path.read_text())
print("Diagnostic threshold: P < 1e-6.")
print("No variants removed. Flagged records saved for investigation.")
