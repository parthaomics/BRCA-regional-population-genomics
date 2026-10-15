from pathlib import Path
import csv
import hashlib

project = Path("/mnt/c/BRCA_October26")
expected = {
    "BRCA1_gene": (579, "17"),
    "BRCA2_gene": (298, "13"),
    "BRCA1_flank1Mb": (9954, "17"),
    "BRCA2_flank1Mb": (10989, "13"),
}

def read_table(path, header_prefix):
    with path.open() as handle:
        for line in handle:
            if line.startswith(header_prefix):
                header = line.strip().split()
                break
        else:
            raise ValueError(f"No expected header: {path}")
        rows = [
            dict(zip(header, line.strip().split()))
            for line in handle
            if line.strip() and not line.startswith("#")
        ]
    return rows

def fingerprint(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()

summary = []
sample_order = None
variant_sets = {}
fingerprints = []

for name, (expected_variants, chromosome) in expected.items():
    prefix = project / "analysis/regions" / name
    paths = [Path(str(prefix) + suffix)
             for suffix in (".pgen", ".pvar", ".psam")]

    for path in paths:
        if not path.is_file() or path.stat().st_size == 0:
            raise FileNotFoundError(f"Missing or empty input: {path}")

    variants = read_table(paths[1], "#CHROM")
    samples = read_table(paths[2], "#")

    sample_ids = [
        (r.get("#FID", r.get("FID", "0")), r["IID"])
        for r in samples
    ]
    iids = [r["IID"] for r in samples]

    if len(samples) != 2503 or len(set(iids)) != 2503:
        raise ValueError(f"{name}: expected 2,503 unique individuals")
    if "NA20318" in iids:
        raise ValueError(f"{name}: excluded individual NA20318 is present")
    if sample_order is None:
        sample_order = sample_ids
    elif sample_ids != sample_order:
        raise ValueError(f"{name}: sample identities or order differ")

    if len(variants) != expected_variants:
        raise ValueError(
            f"{name}: expected {expected_variants} variants, "
            f"found {len(variants)}"
        )

    keys = set()
    ids = set()
    for row in variants:
        chrom = row["#CHROM"].removeprefix("chr")
        pos = int(row["POS"])
        ref, alt = row["REF"], row["ALT"]
        vid = row["ID"]
        key = (chrom, pos, ref, alt)

        if chrom != chromosome:
            raise ValueError(f"{name}: unexpected chromosome")
        if "," in alt or not set(ref + alt).issubset(set("ACGT")):
            raise ValueError(f"{name}: unexpected allele representation")
        if vid != f"{chrom}:{pos}:{ref}:{alt}":
            raise ValueError(f"{name}: ID does not match alleles: {vid}")
        if key in keys or vid in ids:
            raise ValueError(f"{name}: duplicate variant identity")
        keys.add(key)
        ids.add(vid)

    variant_sets[name] = keys
    summary.append([name, len(samples), len(variants)])
    for path in paths:
        fingerprints.append((fingerprint(path), str(path)))

    print(f"PASS: {name}: {len(samples):,} samples; "
          f"{len(variants):,} unique variants")

for gene in ("BRCA1", "BRCA2"):
    if not variant_sets[f"{gene}_gene"].issubset(
        variant_sets[f"{gene}_flank1Mb"]
    ):
        raise ValueError(f"{gene}: gene variants missing from extended region")

panel_path = (
    project / "metadata/integrated_call_samples_v3.20130502.ALL.panel"
)
panel = read_table(panel_path, "sample")
by_iid = {}
for row in panel:
    iid = row["sample"]
    if iid in by_iid:
        raise ValueError(f"Duplicate panel sample: {iid}")
    by_iid[iid] = row

counts = {}
for _, iid in sample_order:
    if iid not in by_iid:
        raise ValueError(f"Sample absent from population panel: {iid}")
    pop = by_iid[iid]["super_pop"]
    counts[pop] = counts.get(pop, 0) + 1

expected_counts = {
    "AFR": 660, "AMR": 347, "EAS": 504, "EUR": 503, "SAS": 489
}
if counts != expected_counts:
    raise ValueError(f"Unexpected super-population counts: {counts}")

print("\nPASS: population panel matches all 2,503 individuals")
for pop in sorted(counts):
    print(f"{pop}: {counts[pop]}")

pedigree = project / "metadata/1000G_phase3_pedigree.ped"
if not pedigree.is_file() or pedigree.stat().st_size == 0:
    raise FileNotFoundError(f"Missing pedigree file: {pedigree}")

fingerprints.extend([
    (fingerprint(panel_path), str(panel_path)),
    (fingerprint(pedigree), str(pedigree)),
])

with (project / "logs/60_PCA_ML_input_counts.tsv").open(
    "w", newline=""
) as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow(["dataset", "samples", "variants"])
    writer.writerows(summary)

with (project / "metadata/60_PCA_ML_inputs.sha256").open("w") as handle:
    for digest, path in fingerprints:
        handle.write(f"{digest}  {path}\n")

print("\nINPUT CHECKS PASSED.")
print("Combined gene-boundary candidate inventory: 877 variants.")
print("Combined extended-region candidate inventory: 20,943 variants.")
print("Pedigree file located; family grouping remains pending.")
print("PGEN fingerprints recorded; genotype decoding is not tested here.")
print("No PCA, data splitting or model training performed.")
