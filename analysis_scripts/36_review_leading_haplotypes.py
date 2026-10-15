from pathlib import Path
from collections import defaultdict
import csv

folder = Path("/mnt/c/BRCA_October26/tables/haplotypes")
pops = ("AFR", "AMR", "EAS", "EUR", "SAS")

def read_table(name):
    with (folder / name).open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))

rows = read_table("common_haplotype_comparison.tsv")
coverage_rows = read_table("common_haplotype_population_coverage.tsv")

coverage = {}
for row in coverage_rows:
    key = (row["gene"], row["block_ID"], row["population"])
    if key in coverage:
        raise ValueError(f"Duplicate coverage record: {key}")
    coverage[key] = float(row["omitted_frequency_mass"])

groups = defaultdict(list)
for row in rows:
    groups[(row["gene"], row["block_ID"])].append(row)

columns = [
    "gene", "block_ID", "defining_populations",
    "start", "end", "markers",
    "haplotype_ID", "REF_ALT_code",
    "maximum_frequency_difference",
    "lowest_frequency_groups", "highest_frequency_groups",
    *[f"count_{pop}" for pop in pops],
    *[f"frequency_{pop}" for pop in pops],
    *[f"omitted_frequency_mass_{pop}" for pop in pops]
]

leading = []
for (gene, block), block_rows in sorted(groups.items()):
    top = min(block_rows, key=lambda row: (
        -float(row["maximum_frequency_difference"]),
        -float(row["maximum_frequency"]),
        row["haplotype_ID"]
    ))
    output = {column: top[column] for column in columns
              if column in top}

    for pop in pops:
        key = (gene, block, pop)
        if key not in coverage:
            raise ValueError(f"Missing coverage record: {key}")
        output[f"omitted_frequency_mass_{pop}"] = coverage[key]

    leading.append(output)

leading_path = folder / "leading_haplotype_per_block.tsv"
with leading_path.open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
    writer.writeheader()
    writer.writerows(leading)

# Save marker-by-marker alleles for the two leading examples.
selected_blocks = {"BRCA1_B002", "BRCA2_B007"}
marker_rows = read_table("block_marker_order.tsv")
selected_markers = [
    row for row in marker_rows if row["block_ID"] in selected_blocks
]

if {row["block_ID"] for row in selected_markers} != selected_blocks:
    raise ValueError("Missing marker definitions for selected blocks.")

marker_path = folder / "leading_example_marker_alleles.tsv"
marker_columns = [
    "gene", "block_ID", "marker_order", "variant_ID",
    "chromosome", "position", "REF", "ALT",
    "haplotype_ID", "haplotype_allele"
]
tops = {row["block_ID"]: row for row in leading}

with marker_path.open("w", newline="") as handle:
    writer = csv.DictWriter(
        handle, fieldnames=marker_columns, delimiter="\t"
    )
    writer.writeheader()

    for marker in selected_markers:
        top = tops[marker["block_ID"]]
        code = top["REF_ALT_code"]
        order = int(marker["marker_order"])

        if len(code) != int(top["markers"]) or \
           not 1 <= order <= len(code):
            raise ValueError("Haplotype code and marker order mismatch.")

        digit = code[order - 1]
        if digit not in ("0", "1"):
            raise ValueError("Unexpected haplotype code.")

        output = dict(marker)
        output["haplotype_ID"] = top["haplotype_ID"]
        output["haplotype_allele"] = (
            marker["REF"] if digit == "0" else marker["ALT"]
        )
        writer.writerow(output)

print("=== Leading haplotype in each block ===")
print("block\tmarkers\tmaximum_difference\tAFR\tAMR\tEAS\tEUR\tSAS")
for row in leading:
    frequencies = "\t".join(
        f'{float(row[f"frequency_{pop}"]):.4f}' for pop in pops
    )
    print(
        f'{row["block_ID"]}\t{row["markers"]}\t'
        f'{float(row["maximum_frequency_difference"]):.6f}\t'
        f'{frequencies}'
    )

print("\n=== Omitted frequency mass for the two leading examples ===")
for row in leading:
    if row["block_ID"] in selected_blocks:
        print(row["block_ID"])
        for pop in pops:
            omitted = row[f"omitted_frequency_mass_{pop}"]
            print(f"  {pop}: {omitted:.4%}")

print("\n=== Marker alleles for the two leading examples ===")
for marker in selected_markers:
    top = tops[marker["block_ID"]]
    digit = top["REF_ALT_code"][int(marker["marker_order"]) - 1]
    allele = marker["REF"] if digit == "0" else marker["ALT"]
    print(
        f'{marker["block_ID"]}\t{marker["marker_order"]}\t'
        f'{marker["variant_ID"]}\tallele={allele}'
    )

print("\nREVIEW TABLES SAVED.")
print(leading_path)
print(marker_path)
print("Complete frequency tables unchanged.")
