from pathlib import Path
from collections import defaultdict
import csv
import math

project = Path("/mnt/c/BRCA_October26")
folder = project / "tables/haplotypes"
pops = ("AFR", "AMR", "EAS", "EUR", "SAS")
threshold = 0.01

source = folder / "block_haplotype_frequencies.tsv"
common_path = folder / "common_haplotype_comparison.tsv"
summary_path = folder / "common_haplotype_block_summary.tsv"
coverage_path = folder / "common_haplotype_population_coverage.tsv"

definitions = {}
with (folder / "block_definitions.tsv").open() as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        key = (row["gene"], row["block_ID"])
        if key in definitions:
            raise ValueError(f"Duplicate block definition: {key}")
        definitions[key] = row

groups = defaultdict(list)

with source.open() as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    original_columns = reader.fieldnames
    seen = set()

    for row in reader:
        key = (row["gene"], row["block_ID"])
        identity = (key, row["haplotype_ID"])
        if identity in seen:
            raise ValueError(f"Duplicate haplotype: {identity}")
        seen.add(identity)

        if key not in definitions:
            raise ValueError(f"Missing block definition: {key}")

        af = [float(row[f"frequency_{pop}"]) for pop in pops]
        counts = [int(row[f"count_{pop}"]) for pop in pops]

        if any(not math.isfinite(x) or not 0 <= x <= 1 for x in af):
            raise ValueError(f"Invalid frequency: {identity}")
        if any(n < 0 for n in counts) or \
           sum(counts) != int(row["total_count"]):
            raise ValueError(f"Invalid counts: {identity}")

        groups[key].append((row, af))

if set(groups) != set(definitions):
    raise ValueError("Frequency tables do not cover all block definitions.")

extra_columns = [
    "defining_populations", "markers", "start", "end",
    "minimum_frequency", "maximum_frequency",
    "maximum_frequency_difference",
    "lowest_frequency_groups", "highest_frequency_groups"
]

with common_path.open("w", newline="") as ch, \
     summary_path.open("w", newline="") as sh, \
     coverage_path.open("w", newline="") as ph:

    common = csv.DictWriter(
        ch, fieldnames=original_columns + extra_columns, delimiter="\t"
    )
    summary = csv.writer(sh, delimiter="\t")
    coverage = csv.writer(ph, delimiter="\t")

    common.writeheader()
    summary.writerow([
        "gene", "block_ID", "defining_populations", "markers",
        "all_observed_haplotypes", "displayed_haplotypes",
        "largest_displayed_frequency_difference", "top_haplotype_ID"
    ])
    coverage.writerow([
        "gene", "block_ID", "population",
        "display_threshold", "displayed_frequency_mass",
        "omitted_frequency_mass"
    ])

    for key in sorted(groups):
        gene, block_id = key
        definition = definitions[key]
        rows = groups[key]

        for index, pop in enumerate(pops):
            total = math.fsum(af[index] for _, af in rows)
            if abs(total - 1) > 1e-10:
                raise ValueError(f"Frequency sum mismatch: {block_id} {pop}")

        displayed = []
        for original, af in rows:
            if max(af) < threshold:
                continue

            row = dict(original)
            minimum, maximum = min(af), max(af)
            row.update({
                "defining_populations": definition["defining_populations"],
                "markers": definition["markers"],
                "start": definition["start"],
                "end": definition["end"],
                "minimum_frequency": minimum,
                "maximum_frequency": maximum,
                "maximum_frequency_difference": maximum - minimum,
                "lowest_frequency_groups": ";".join(
                    pop for pop, value in zip(pops, af)
                    if abs(value - minimum) <= 1e-12
                ),
                "highest_frequency_groups": ";".join(
                    pop for pop, value in zip(pops, af)
                    if abs(value - maximum) <= 1e-12
                )
            })
            displayed.append((row, af))

        displayed.sort(key=lambda item: (
            -item[0]["maximum_frequency_difference"],
            -item[0]["maximum_frequency"],
            item[0]["haplotype_ID"]
        ))

        for row, _ in displayed:
            common.writerow(row)

        top = displayed[0][0] if displayed else None
        summary.writerow([
            gene, block_id, definition["defining_populations"],
            definition["markers"], len(rows), len(displayed),
            top["maximum_frequency_difference"] if top else "NA",
            top["haplotype_ID"] if top else "NA"
        ])

        for index, pop in enumerate(pops):
            mass = math.fsum(af[index] for _, af in displayed)
            coverage.writerow([
                gene, block_id, pop, threshold,
                mass, max(0.0, 1.0 - mass)
            ])

        print(
            f"{block_id}: {len(displayed)} of {len(rows)} haplotypes "
            f"displayed; largest frequency difference="
            f"{top['maximum_frequency_difference']:.6f}"
            if top else
            f"{block_id}: no haplotypes meet the display threshold.",
            flush=True
        )

print("\nCOMMON-HAPLOTYPE COMPARISON COMPLETE.")
print("Display rule: frequency >=1% in at least one super-population.")
print("Displayed frequencies are not renormalised.")
print("Complete haplotype frequencies preserved.")
print("Differences are descriptive; no significance tests performed.")
print(f"Saved: {common_path}")
print(f"Saved: {summary_path}")
print(f"Saved: {coverage_path}")
