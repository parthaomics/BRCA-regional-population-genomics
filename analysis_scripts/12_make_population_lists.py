from pathlib import Path
import csv
from collections import defaultdict

p = Path("/mnt/c/BRCA_October26")

def read_ids(path):
    lines = path.read_text().splitlines()
    header = lines[0].lstrip("#").split()
    return {
        fields[header.index("IID")]
        for line in lines[1:] if line.strip()
        for fields in [line.split()]
    }

ids = read_ids(p / "qc/chr17_primary_qc.psam")
assert ids == read_ids(p / "qc/chr13_primary_qc.psam")
assert len(ids) == 2503
assert "NA20318" not in ids

with (p / "metadata/selected_cohort.tsv").open() as handle:
    metadata = {
        row["sample"]: row
        for row in csv.DictReader(handle, delimiter="\t")
    }

assert ids <= metadata.keys()

populations = defaultdict(list)
superpopulations = defaultdict(list)

for iid in sorted(ids):
    row = metadata[iid]
    populations[row["population"]].append(iid)
    superpopulations[row["super_population"]].append(iid)

assert len(populations) == 26
assert len(superpopulations) == 5

for groups in (populations, superpopulations):
    for name, members in sorted(groups.items()):
        (p / f"metadata/keep/{name}.txt").write_text(
            "".join(f"{iid}\t{iid}\n" for iid in members)
        )

(p / "metadata/26_population_names.txt").write_text(
    "\n".join(sorted(populations)) + "\n"
)

with (p / "tables/primary_population_counts.tsv").open("w") as out:
    out.write("group_type\tpopulation\tsamples\n")
    for kind, groups in (
        ("population", populations),
        ("super_population", superpopulations)
    ):
        for name, members in sorted(groups.items()):
            out.write(f"{kind}\t{name}\t{len(members)}\n")

print((p / "tables/primary_population_counts.tsv").read_text())
