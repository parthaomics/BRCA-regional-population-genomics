from pathlib import Path
import csv
import re

project = Path("/mnt/c/BRCA_October26")
selected = set(
    (project / "metadata/original_2504_sample_ids.txt")
    .read_text().splitlines()
)
assert len(selected) == 2504

pedigree = project / "metadata/1000G_phase3_pedigree.ped"

with pedigree.open(newline="") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    reader.fieldnames = [name.strip() for name in reader.fieldnames]
    rows = list(reader)

required = [
    "Individual ID", "Paternal ID", "Maternal ID",
    "Population", "Relationship", "Siblings",
    "Second Order", "Third Order", "Children"
]
assert all(name in reader.fieldnames for name in required), \
    f"Unexpected columns: {reader.fieldnames}"

records = {}
for row in rows:
    iid = row["Individual ID"].strip()
    if iid in selected:
        assert iid not in records, f"Duplicate pedigree record: {iid}"
        records[iid] = row

missing = selected - records.keys()
assert not missing, f"Missing pedigree records: {sorted(missing)}"

fields = [
    "Paternal ID", "Maternal ID", "Siblings",
    "Second Order", "Third Order", "Children"
]

flagged = []
within_cohort = []

for iid, row in sorted(records.items()):
    values = {field: (row.get(field) or "").strip() for field in fields}

    # Preserve every nonempty relationship entry for review.
    if (row["Relationship"].strip().lower() != "unrel"
        or any(value not in ("", "0", ".", "NA")
               for value in values.values())):
        flagged.append(row)

    for field, value in values.items():
        relative_ids = set(re.findall(r"(?:HG|NA)\d+", value))
        for relative in sorted(relative_ids & selected):
            if relative != iid:
                within_cohort.append([iid, field, relative])

with (project / "tables/selected_cohort_pedigree.tsv").open(
    "w", newline=""
) as handle:
    writer = csv.DictWriter(
        handle, fieldnames=reader.fieldnames, delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(records[iid] for iid in sorted(records))

with (project / "tables/pedigree_records_for_review.tsv").open(
    "w", newline=""
) as handle:
    writer = csv.DictWriter(
        handle, fieldnames=reader.fieldnames, delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(flagged)

with (project / "tables/documented_relative_links.tsv").open(
    "w", newline=""
) as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow(["sample", "relationship_field", "relative_in_cohort"])
    writer.writerows(within_cohort)

print(f"Selected samples matched to pedigree: {len(records)}")
print(f"Records with relationship information to review: {len(flagged)}")
print(f"Documented relative links within selected cohort: {len(within_cohort)}")
print("Links can be reciprocal; this is not a count of unique pairs.")

print("\nFirst 10 records requiring review:")
for row in flagged[:10]:
    print(" | ".join(
        f"{field}: {row.get(field, '')}"
        for field in ["Individual ID", "Relationship"] + fields
    ))

print("\nNo samples removed.")
print("Pedigree review does not establish genetic unrelatedness.")
