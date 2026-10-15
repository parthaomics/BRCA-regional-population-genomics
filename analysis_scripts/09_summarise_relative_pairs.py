from pathlib import Path
import csv
from collections import defaultdict, Counter

project = Path("/mnt/c/BRCA_October26")
pairs = defaultdict(set)

with (project / "tables/documented_relative_links.tsv").open() as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        pair = tuple(sorted([
            row["sample"], row["relative_in_cohort"]
        ]))
        pairs[pair].add(row["relationship_field"])

with (project / "metadata/selected_cohort.tsv").open() as handle:
    metadata = {
        row["sample"]: row
        for row in csv.DictReader(handle, delimiter="\t")
    }

output = project / "tables/documented_unique_relative_pairs.tsv"

with output.open("w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow([
        "sample_1", "sample_2", "relationship_fields",
        "population_1", "population_2"
    ])
    for (a, b), relationships in sorted(pairs.items()):
        writer.writerow([
            a, b, ";".join(sorted(relationships)),
            metadata[a]["population"],
            metadata[b]["population"]
        ])

print(f"Unique documented relative pairs: {len(pairs)}")

types = Counter(
    ";".join(sorted(relationships))
    for relationships in pairs.values()
)
for relationship, count in sorted(types.items()):
    print(f"{relationship}: {count} pairs")

print("\nPair details:")
print(output.read_text())

print("No samples removed.")
