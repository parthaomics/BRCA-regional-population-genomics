from pathlib import Path
import csv

p = Path("/mnt/c/BRCA_October26")

group_sets = {
    "5superpop": ["AFR", "EUR", "EAS", "SAS", "AMR"],
    "26pop": (
        p / "metadata/26_population_names.txt"
    ).read_text().splitlines()
}

def read_table(path):
    with path.open() as handle:
        header = None
        for line in handle:
            if line.startswith("##") or not line.strip():
                continue
            if header is None:
                header = line.lstrip("#").split()
                continue
            yield dict(zip(header, line.split()))

summaries = []

for gene in ("BRCA1", "BRCA2"):
    for dataset in ("gene", "flank1Mb", "flank500kb"):
        variants = list(read_table(
            p / f"analysis/regions/{gene}_{dataset}.pvar"
        ))
        assert len({r["ID"] for r in variants}) == len(variants)

        for resolution, groups in group_sets.items():
            frequencies = {}

            for group in groups:
                path = (
                    p / "analysis/frequencies"
                    / f"{gene}_{dataset}_{group}.afreq"
                )
                records = list(read_table(path))
                assert len(records) == len(variants)
                frequencies[group] = {r["ID"]: r for r in records}
                assert len(frequencies[group]) == len(records)

            output_rows = []

            for variant in variants:
                vid = variant["ID"]
                values = {}
                counts = {}

                for group in groups:
                    record = frequencies[group][vid]
                    assert (record["REF"], record["ALT"]) == (
                        variant["REF"], variant["ALT"]
                    )
                    values[group] = float(record["ALT_FREQS"])
                    counts[group] = int(record["OBS_CT"])

                minimum = min(values.values())
                maximum = max(values.values())

                row = {
                    "CHROM": variant["CHROM"],
                    "POS": variant["POS"],
                    "ID": vid,
                    "REF": variant["REF"],
                    "ALT": variant["ALT"],
                    "MIN_AF": minimum,
                    "MAX_AF": maximum,
                    "MAX_DIFF": maximum - minimum,
                    "LOWEST_AF_GROUPS": ";".join(
                        g for g in groups if values[g] == minimum
                    ),
                    "HIGHEST_AF_GROUPS": ";".join(
                        g for g in groups if values[g] == maximum
                    )
                }

                for group in groups:
                    row[f"ALT_AF_{group}"] = values[group]
                    row[f"OBS_ALLELES_{group}"] = counts[group]

                output_rows.append(row)

            output_rows.sort(
                key=lambda r: (-r["MAX_DIFF"], int(r["POS"]), r["ID"])
            )

            output = (
                p / "tables"
                / f"{gene}_{dataset}_{resolution}_frequency_comparison.tsv"
            )
            with output.open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle,
                    fieldnames=list(output_rows[0]),
                    delimiter="\t"
                )
                writer.writeheader()
                writer.writerows(output_rows)

            top = output_rows[0]
            summaries.append({
                "gene": gene,
                "dataset": dataset,
                "resolution": resolution,
                "variants": len(output_rows),
                "largest_AF_difference": top["MAX_DIFF"],
                "top_variant": top["ID"],
                "lowest_AF_groups": top["LOWEST_AF_GROUPS"],
                "highest_AF_groups": top["HIGHEST_AF_GROUPS"]
            })

summary = p / "tables/population_frequency_summary.tsv"

with summary.open("w", newline="") as handle:
    writer = csv.DictWriter(
        handle, fieldnames=list(summaries[0]), delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(summaries)

print(summary.read_text())
print("COMPLETE: 12 frequency-comparison tables and one summary saved.")
