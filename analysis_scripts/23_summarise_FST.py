from pathlib import Path
import csv
import math
import statistics

p = Path("/mnt/c/BRCA_October26")
summaries = []
pairwise = []
results = {}

for gene in ("BRCA1", "BRCA2"):
    for dataset in ("gene", "flank1Mb", "flank500kb"):
        for resolution, expected in (("5superpop", 10), ("26pop", 325)):
            path = (
                p / "analysis/FST"
                / f"{gene}_{dataset}_{resolution}.fst.summary"
            )

            rows = []
            with path.open() as handle:
                header = handle.readline().lstrip("#").split()
                assert header == ["POP1", "POP2", "WC_FST"]

                for line in handle:
                    if not line.strip():
                        continue
                    pop1, pop2, value = line.split()
                    fst = float(value)
                    assert math.isfinite(fst), \
                        f"Non-finite FST in {path}: {line}"
                    pair = tuple(sorted((pop1, pop2)))
                    rows.append((pair, fst))

            assert len(rows) == expected
            assert len({pair for pair, _ in rows}) == expected

            results[(gene, dataset, resolution)] = dict(rows)
            values = [value for _, value in rows]
            lowest = min(rows, key=lambda x: x[1])
            highest = max(rows, key=lambda x: x[1])

            summaries.append({
                "gene": gene,
                "dataset": dataset,
                "resolution": resolution,
                "population_pairs": len(rows),
                "descriptive_mean_pairwise_FST": statistics.mean(values),
                "median_pairwise_FST": statistics.median(values),
                "lowest_pair": "--".join(lowest[0]),
                "lowest_FST": lowest[1],
                "highest_pair": "--".join(highest[0]),
                "highest_FST": highest[1],
                "negative_estimates": sum(v < 0 for v in values)
            })

            for pair, value in rows:
                pairwise.append({
                    "gene": gene,
                    "dataset": dataset,
                    "resolution": resolution,
                    "POP1": pair[0],
                    "POP2": pair[1],
                    "WC_FST": value
                })

comparisons = []
for gene in ("BRCA1", "BRCA2"):
    for resolution in ("5superpop", "26pop"):
        gene_values = results[(gene, "gene", resolution)]
        large = results[(gene, "flank1Mb", resolution)]
        small = results[(gene, "flank500kb", resolution)]
        assert gene_values.keys() == large.keys() == small.keys()

        for pair in sorted(gene_values):
            comparisons.append({
                "gene": gene,
                "resolution": resolution,
                "POP1": pair[0],
                "POP2": pair[1],
                "gene_FST": gene_values[pair],
                "flank1Mb_FST": large[pair],
                "flank500kb_FST": small[pair],
                "flank1Mb_minus_gene": large[pair] - gene_values[pair],
                "flank1Mb_minus_flank500kb": large[pair] - small[pair]
            })

def save(name, rows):
    with (p / "tables" / name).open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(rows[0]), delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(rows)

save("FST_descriptive_summary.tsv", summaries)
save("FST_all_pairwise_estimates.tsv", pairwise)
save("FST_window_comparisons.tsv", comparisons)

print(
    "gene\tdataset\tresolution\tmean_pairwise_FST\t"
    "lowest_pair\tlowest_FST\thighest_pair\thighest_FST"
)
for row in summaries:
    print(
        f'{row["gene"]}\t{row["dataset"]}\t{row["resolution"]}\t'
        f'{row["descriptive_mean_pairwise_FST"]:.6f}\t'
        f'{row["lowest_pair"]}\t{row["lowest_FST"]:.6f}\t'
        f'{row["highest_pair"]}\t{row["highest_FST"]:.6f}'
    )

print("\nThree tables saved. Negative estimates preserved.")
print("Window differences are descriptive; no significance tests performed.")
