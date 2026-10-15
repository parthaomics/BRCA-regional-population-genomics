from pathlib import Path
import csv
import gzip
import math

project = Path("/mnt/c/BRCA_October26")
(project / "tables").mkdir(exist_ok=True)

bin_path = project / "tables/LD_decay_10kb.tsv"
summary_path = project / "tables/LD_report_summary.tsv"

with bin_path.open("w", newline="") as bins_handle, \
     summary_path.open("w", newline="") as summary_handle:

    bins_writer = csv.writer(bins_handle, delimiter="\t")
    summary_writer = csv.writer(summary_handle, delimiter="\t")

    bins_writer.writerow([
        "gene", "dataset", "population",
        "distance_min_bp", "distance_max_bp",
        "valid_pairs", "mean_r2",
        "fraction_r2_ge_0.2", "fraction_r2_ge_0.8"
    ])
    summary_writer.writerow([
        "gene", "dataset", "population",
        "reported_pairs", "valid_pairs", "nonfinite_pairs",
        "same_position_pairs", "maximum_distance_bp",
        "compressed_bytes"
    ])

    for gene in ("BRCA1", "BRCA2"):
        for dataset in ("gene", "flank1Mb"):
            for pop in ("AFR", "AMR", "EAS", "EUR", "SAS"):
                path = project / "analysis/LD" / (
                    f"{gene}_{dataset}_{pop}.vcor.gz"
                )

                # Each bin stores count, sum(r2), count >=0.2,
                # and count >=0.8. Bin -1 is distance zero.
                bins = {}
                reported = valid = nonfinite = same_pos = max_dist = 0

                with gzip.open(path, "rt") as handle:
                    header = handle.readline().strip().split()
                    required = (
                        "#CHROM_A", "POS_A", "CHROM_B",
                        "POS_B", "UNPHASED_R2"
                    )
                    indices = {name: header.index(name)
                               for name in required}

                    for line in handle:
                        if not line.strip():
                            continue
                        fields = line.split()
                        reported += 1

                        if fields[indices["#CHROM_A"]] != \
                           fields[indices["CHROM_B"]]:
                            raise ValueError(
                                f"Interchromosomal pair in {path}"
                            )

                        distance = abs(
                            int(fields[indices["POS_B"]]) -
                            int(fields[indices["POS_A"]])
                        )
                        if distance > 1_000_000:
                            raise ValueError(
                                f"Pair exceeds 1 Mb in {path}"
                            )

                        max_dist = max(max_dist, distance)
                        same_pos += int(distance == 0)

                        text = fields[indices["UNPHASED_R2"]]
                        if text.lower() in {
                            "nan", "-nan", "na", ".", "inf", "-inf"
                        }:
                            nonfinite += 1
                            continue

                        r2 = float(text)
                        if not math.isfinite(r2):
                            nonfinite += 1
                            continue
                        if not 0 <= r2 <= 1:
                            raise ValueError(
                                f"Invalid r2={r2} in {path}"
                            )

                        valid += 1
                        key = -1 if distance == 0 else (
                            (distance - 1) // 10_000
                        )
                        values = bins.setdefault(key, [0, 0.0, 0, 0])
                        values[0] += 1
                        values[1] += r2
                        values[2] += int(r2 >= 0.2)
                        values[3] += int(r2 >= 0.8)

                if valid == 0:
                    raise ValueError(f"No valid LD pairs in {path}")

                for key, values in sorted(bins.items()):
                    count, total, above02, above08 = values
                    lower = 0 if key == -1 else key * 10_000 + 1
                    upper = 0 if key == -1 else (key + 1) * 10_000
                    bins_writer.writerow([
                        gene, dataset, pop, lower, upper,
                        count, total / count,
                        above02 / count, above08 / count
                    ])

                summary_writer.writerow([
                    gene, dataset, pop,
                    reported, valid, nonfinite, same_pos,
                    max_dist, path.stat().st_size
                ])
                summary_handle.flush()
                bins_handle.flush()

                print(
                    f"PASS: {gene} {dataset} {pop}: "
                    f"{valid:,} valid pairs; "
                    f"maximum distance {max_dist:,} bp",
                    flush=True
                )

print("\nLD SUMMARIES COMPLETE.")
print(f"Distance bins: {bin_path}")
print(f"Report counts: {summary_path}")
print("Same-position pairs are reported separately at distance zero.")
print("No FST confidence intervals calculated yet.")
