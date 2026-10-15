from pathlib import Path
import csv
import re

project = Path("/mnt/c/BRCA_October26")
out = project / "analysis/annotation/input"

def read_pvar(path):
    records = []
    header = None

    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                header = line.lstrip("#").split()
                continue
            if header is None:
                raise ValueError(f"Missing PVAR header: {path}")

            values = line.split()
            if len(values) != len(header):
                raise ValueError(f"Malformed PVAR record: {path}")
            row = dict(zip(header, values))

            chrom = row["CHROM"].removeprefix("chr")
            pos = int(row["POS"])
            ref, alt = row["REF"], row["ALT"]

            if not all(re.fullmatch(r"[ACGT]+", a) for a in (ref, alt)):
                raise ValueError(f"Invalid or multiallelic record: {row['ID']}")
            if ref == alt or abs(len(ref) - len(alt)) >= 50:
                raise ValueError(f"Unexpected alleles: {row['ID']}")

            expected_id = f"{chrom}:{pos}:{ref}:{alt}"
            if row["ID"] != expected_id:
                raise ValueError(f"ID/allele mismatch: {row['ID']}")

            records.append({
                "chromosome": chrom,
                "position": pos,
                "variant_ID": row["ID"],
                "REF": ref,
                "ALT": alt,
            })

    keys = [
        (r["chromosome"], r["position"], r["REF"], r["ALT"])
        for r in records
    ]
    if len(keys) != len(set(keys)):
        raise ValueError(f"Duplicate allele records: {path}")
    return records

specs = [
    ("BRCA1", "17", 9954, 579),
    ("BRCA2", "13", 10989, 298),
]

records = []
summary = []

# Check both datasets before writing any output.
for gene, chrom, expected_region, expected_gene in specs:
    region = read_pvar(
        project / f"analysis/regions/{gene}_flank1Mb.pvar"
    )
    gene_records = read_pvar(
        project / f"analysis/regions/{gene}_gene.pvar"
    )

    gene_ids = {r["variant_ID"] for r in gene_records}
    region_ids = {r["variant_ID"] for r in region}

    if len(region) != expected_region:
        raise ValueError(f"{gene}: unexpected regional count")
    if len(gene_records) != expected_gene:
        raise ValueError(f"{gene}: unexpected gene-boundary count")
    if not gene_ids <= region_ids:
        raise ValueError(f"{gene}: gene variants missing from regional input")
    if any(r["chromosome"] != chrom for r in region):
        raise ValueError(f"{gene}: unexpected chromosome")

    for r in region:
        r["gene_region"] = gene
        r["within_gene_boundaries"] = int(r["variant_ID"] in gene_ids)
        r["variant_type"] = (
            "SNP" if len(r["REF"]) == len(r["ALT"]) == 1
            else "indel_or_complex"
        )

    snps = sum(r["variant_type"] == "SNP" for r in region)
    summary.append([
        gene, len(region), len(gene_records),
        len(region) - len(gene_records), snps, len(region) - snps
    ])
    records.extend(region)

records.sort(key=lambda r: (
    int(r["chromosome"]), r["position"], r["REF"], r["ALT"]
))

if len(records) != 20943:
    raise ValueError("Unexpected combined input count")

out.mkdir(parents=True, exist_ok=True)

fields = [
    "gene_region", "chromosome", "position", "variant_ID",
    "REF", "ALT", "within_gene_boundaries", "variant_type",
]

with (out / "BRCA_annotation_variant_inventory.tsv").open(
    "w", newline=""
) as handle:
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(records)

vcf = out / "BRCA_regions_GRCh38_annotation.vcf"
with vcf.open("w") as handle:
    handle.write("##fileformat=VCFv4.2\n")
    handle.write("##reference=GRCh38\n")
    handle.write("##contig=<ID=13,length=114364328>\n")
    handle.write("##contig=<ID=17,length=83257441>\n")
    handle.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

    for r in records:
        handle.write(
            f"{r['chromosome']}\t{r['position']}\t{r['variant_ID']}\t"
            f"{r['REF']}\t{r['ALT']}\t.\t.\t.\n"
        )

counts = out / "annotation_input_counts.tsv"
with counts.open("w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow([
        "gene_region", "annotation_variants", "gene_boundary_variants",
        "outside_gene_variants", "SNPs", "indels_or_complex"
    ])
    writer.writerows(summary)

# Verify the saved VCF.
saved = []
with vcf.open() as handle:
    for line in handle:
        if line.startswith("#"):
            continue
        parts = line.rstrip().split("\t")
        if len(parts) != 8:
            raise ValueError("Malformed saved VCF")
        saved.append((
            parts[0], int(parts[1]), parts[2], parts[3], parts[4]
        ))

expected = [
    (r["chromosome"], r["position"], r["variant_ID"], r["REF"], r["ALT"])
    for r in records
]
if saved != expected:
    raise ValueError("Saved VCF does not match the inventory")

print(counts.read_text())
print("PASS: 20,943 unique variants; saved VCF matches the inventory.")
print("All 877 gene-boundary variants are included.")
print("Existing genomic datasets preserved.")
print("VEP installation and annotation have not started.")
print(f"Files saved in: {out}")
