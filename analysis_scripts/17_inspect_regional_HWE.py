from pathlib import Path
import csv

p = Path("/mnt/c/BRCA_October26")

with (p / "tables/BRCA_regional_HWE_flags.tsv").open() as handle:
    rows = [
        r for r in csv.DictReader(handle, delimiter="\t")
        if r["dataset"] == "flank1Mb"
    ]

print("=== Unique flagged variants in the main regional windows ===")
for gene in ("BRCA1", "BRCA2"):
    print(f"\n{gene}")
    for r in sorted(
        (r for r in rows if r["gene"] == gene),
        key=lambda r: int(r["variant_ID"].split(":")[1])
    ):
        print(
            f'{r["variant_ID"]} | populations={r["flagged_populations"]}'
            f' | excess={r["excess_populations"]}'
            f' | deficit={r["deficit_populations"]}'
            f' | minimum_P={r["minimum_P"]}'
        )

wanted = {r["variant_ID"] for r in rows}

with (p / "tables/HWE_flagged_variants.tsv").open() as handle:
    tests = [
        r for r in csv.DictReader(handle, delimiter="\t")
        if r["variant_ID"] in wanted
    ]

output = p / "tables/BRCA_regional_HWE_genotype_details.tsv"

with output.open("w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow([
        "chromosome", "population", "variant_ID",
        "HOM_A1_CT", "HET_A1_CT", "TWO_AX_CT",
        "observed_heterozygosity", "expected_heterozygosity", "P"
    ])

    groups = {}
    for r in tests:
        groups.setdefault(
            (r["chromosome"], r["population"]), set()
        ).add(r["variant_ID"])

    for (chrom, pop), ids in sorted(groups.items()):
        path = p / f"analysis/HWE/chr{chrom}_{pop}.hardy"
        with path.open() as source:
            header = source.readline().lstrip("#").split()
            for line in source:
                if not line.strip():
                    continue
                r = dict(zip(header, line.split()))
                if r["ID"] in ids:
                    writer.writerow([
                        chrom, pop, r["ID"], r["HOM_A1_CT"],
                        r["HET_A1_CT"], r["TWO_AX_CT"],
                        r["O(HET_A1)"], r["E(HET_A1)"], r["P"]
                    ])

print("\nGenotype details saved. No variants removed.")
