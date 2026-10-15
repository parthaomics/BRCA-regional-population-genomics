from pathlib import Path
import csv
from collections import defaultdict

p = Path("/mnt/c/BRCA_October26")
variants = defaultdict(list)

with (p / "tables/HWE_flagged_variants.tsv").open() as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        variants[(row["chromosome"], row["variant_ID"])].append(row)

outpath = p / "tables/HWE_variant_recurrence.tsv"

with outpath.open("w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow([
        "chromosome", "variant_ID", "flagged_populations",
        "excess_populations", "deficit_populations",
        "minimum_P", "population_names"
    ])
    for (chrom, vid), rows in sorted(variants.items()):
        writer.writerow([
            chrom, vid,
            len({r["population"] for r in rows}),
            len({r["population"] for r in rows if r["direction"] == "excess"}),
            len({r["population"] for r in rows if r["direction"] == "deficit"}),
            min(float(r["P"]) for r in rows),
            ";".join(sorted({r["population"] for r in rows}))
        ])

for chrom in ("17", "13"):
    groups = [rows for (c, _), rows in variants.items() if c == chrom]
    print(f"\nChromosome {chrom}:")
    print(f"Unique variants flagged in any population: {len(groups)}")
    for threshold in (2, 5, 10):
        count = sum(
            len({r["population"] for r in rows}) >= threshold
            for rows in groups
        )
        print(f"Flagged in at least {threshold} populations: {count}")

print("\nReport saved. No variants removed.")
