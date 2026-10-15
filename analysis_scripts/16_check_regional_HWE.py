from pathlib import Path
import csv

p = Path("/mnt/c/BRCA_October26")

genes = [
    ("BRCA1", "17", 43044295, 43170327),
    ("BRCA2", "13", 32315077, 32400268)
]

windows = []
for gene, chrom, start, end in genes:
    for label, flank in [
        ("gene", 0),
        ("flank1Mb", 1000000),
        ("flank500kb", 500000)
    ]:
        windows.append((gene, chrom, label, start-flank, end+flank))

with (p / "metadata/BRCA_window_definitions.tsv").open("w") as out:
    out.write(
        "gene\tchromosome\tdataset\tstart\tend\t"
        "coordinate_convention\tannotation_release\n"
    )
    for gene, chrom, label, start, end in windows:
        out.write(
            f"{gene}\t{chrom}\t{label}\t{start}\t{end}\t"
            "1-based inclusive\tNCBI RefSeq RS_2025_08\n"
        )

with (p / "tables/HWE_variant_recurrence.tsv").open() as handle:
    flags = list(csv.DictReader(handle, delimiter="\t"))

counts = {(gene, label): 0 for gene, _, label, _, _ in windows}

for chrom in ("17", "13"):
    with (p / f"qc/chr{chrom}_primary_qc.pvar").open() as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            pos = int(line.split("\t")[1])
            for gene, chromosome, label, start, end in windows:
                if chromosome == chrom and start <= pos <= end:
                    counts[(gene, label)] += 1

summary = p / "tables/BRCA_regional_HWE_summary.tsv"
details = p / "tables/BRCA_regional_HWE_flags.tsv"

with summary.open("w") as out, details.open("w") as detail:
    out.write(
        "gene\tdataset\tvariants\tunique_flagged_variants\t"
        "flagged_in_at_least_5_populations\n"
    )
    detail.write(
        "gene\tdataset\tvariant_ID\tflagged_populations\t"
        "excess_populations\tdeficit_populations\tminimum_P\n"
    )

    for gene, chrom, label, start, end in windows:
        selected = [
            r for r in flags
            if r["chromosome"] == chrom
            and start <= int(r["variant_ID"].split(":")[1]) <= end
        ]
        recurrent = sum(
            int(r["flagged_populations"]) >= 5 for r in selected
        )
        out.write(
            f"{gene}\t{label}\t{counts[(gene,label)]}\t"
            f"{len(selected)}\t{recurrent}\n"
        )
        for r in selected:
            detail.write("\t".join([
                gene, label, r["variant_ID"], r["flagged_populations"],
                r["excess_populations"], r["deficit_populations"],
                r["minimum_P"]
            ]) + "\n")

print(summary.read_text())
print("Definitions and flag details saved. No variants removed.")
