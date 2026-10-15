from pathlib import Path
from collections import Counter
import csv
import gzip

project = Path("/mnt/c/BRCA_October26")
pops = ("AFR", "AMR", "EAS", "EUR", "SAS")
outdir = project / "tables/haplotypes"
outdir.mkdir(parents=True, exist_ok=True)

# Match sample IDs to their population labels.
sample_pop = {}
with (project / "metadata/primary_population_labels.tsv").open() as handle:
    header = handle.readline().split()
    iid_col = header.index("IID")
    pop_col = header.index("SUPERPOP")
    for line in handle:
        if not line.strip():
            continue
        fields = line.split()
        iid = fields[iid_col]
        if iid in sample_pop:
            raise ValueError(f"Duplicate population record: {iid}")
        sample_pop[iid] = fields[pop_col]

if len(sample_pop) != 2503 or set(sample_pop.values()) != set(pops):
    raise ValueError("Unexpected primary cohort or population labels.")

with (outdir / "block_definitions.tsv").open("w", newline="") as dh, \
     (outdir / "block_marker_order.tsv").open("w", newline="") as mh, \
     (outdir / "block_haplotype_frequencies.tsv").open("w", newline="") as fh, \
     (outdir / "block_haplotype_summary.tsv").open("w", newline="") as sh:

    definitions = csv.writer(dh, delimiter="\t")
    markers = csv.writer(mh, delimiter="\t")
    frequencies = csv.writer(fh, delimiter="\t")
    summaries = csv.writer(sh, delimiter="\t")

    definitions.writerow([
        "gene", "block_ID", "defining_populations",
        "chromosome", "start", "end", "markers"
    ])
    markers.writerow([
        "gene", "block_ID", "marker_order",
        "variant_ID", "chromosome", "position", "REF", "ALT"
    ])
    frequencies.writerow([
        "gene", "block_ID", "haplotype_ID",
        "REF_ALT_code", "total_count",
        *[f"count_{pop}" for pop in pops],
        *[f"frequency_{pop}" for pop in pops]
    ])
    summaries.writerow([
        "gene", "block_ID", "population",
        "samples", "chromosomes_counted", "distinct_haplotypes",
        "most_frequent_haplotype_ID", "highest_frequency"
    ])

    for gene in ("BRCA1", "BRCA2"):
        vcf = project / "analysis/haplotypes/phased" / (
            f"{gene}_gene_SNPs.vcf.gz"
        )
        variants = {}
        samples = None

        with gzip.open(vcf, "rt") as handle:
            for line in handle:
                if line.startswith("##"):
                    continue
                fields = line.rstrip("\n").split("\t")

                if line.startswith("#CHROM"):
                    samples = fields[9:]
                    if len(samples) != 2503 or \
                       len(set(samples)) != 2503 or \
                       set(samples) != set(sample_pop):
                        raise ValueError(f"Sample mismatch: {gene}")
                    continue

                if samples is None:
                    raise ValueError("Missing VCF sample header.")

                chrom, pos, vid, ref, alt = fields[:5]
                if vid in variants:
                    raise ValueError(f"Duplicate variant ID: {vid}")
                if len(ref) != 1 or len(alt) != 1 or \
                   ref not in "ACGT" or alt not in "ACGT":
                    raise ValueError(f"Unexpected SNP alleles: {vid}")
                if len(fields[9:]) != len(samples):
                    raise ValueError(f"Genotype-column mismatch: {vid}")

                gt_index = fields[8].split(":").index("GT")
                calls = []

                for field in fields[9:]:
                    gt = field.split(":")[gt_index]
                    alleles = gt.replace("|", "/").split("/")

                    if len(alleles) != 2 or any(
                        allele not in ("0", "1") for allele in alleles
                    ):
                        raise ValueError(f"Missing/invalid genotype: {vid}")
                    if alleles[0] != alleles[1] and "|" not in gt:
                        raise ValueError(f"Unphased heterozygote: {vid}")

                    calls.append(tuple(alleles))

                variants[vid] = {
                    "chrom": chrom, "pos": int(pos),
                    "ref": ref, "alt": alt, "calls": calls
                }

        indices = {
            pop: [i for i, iid in enumerate(samples)
                  if sample_pop[iid] == pop]
            for pop in pops
        }

        # Deduplicate only blocks with exactly the same marker set.
        blocks = {}
        for pop in pops:
            path = project / "analysis/haplotypes/SNP_only/blocks" / (
                f"{gene}_gene_{pop}.blocks.det"
            )
            with path.open() as handle:
                next(handle)
                for line in handle:
                    if not line.strip():
                        continue
                    fields = line.split()
                    ids = fields[5].split("|")

                    if len(ids) != int(fields[4]) or \
                       len(ids) != len(set(ids)):
                        raise ValueError(f"Invalid block markers: {path}")
                    if any(vid not in variants for vid in ids):
                        raise ValueError(f"Block marker absent from VCF: {path}")

                    ordered = tuple(sorted(
                        ids, key=lambda vid: (variants[vid]["pos"], vid)
                    ))
                    blocks.setdefault(ordered, set()).add(pop)

        for number, (ids, origins) in enumerate(blocks.items(), 1):
            block_id = f"{gene}_B{number:03d}"
            chromosomes = {variants[vid]["chrom"] for vid in ids}
            if len(chromosomes) != 1:
                raise ValueError(f"Mixed chromosomes: {block_id}")

            definitions.writerow([
                gene, block_id, ";".join(sorted(origins)),
                next(iter(chromosomes)),
                min(variants[vid]["pos"] for vid in ids),
                max(variants[vid]["pos"] for vid in ids),
                len(ids)
            ])

            for order, vid in enumerate(ids, 1):
                variant = variants[vid]
                markers.writerow([
                    gene, block_id, order, vid,
                    variant["chrom"], variant["pos"],
                    variant["ref"], variant["alt"]
                ])

            counts = {}
            for pop in pops:
                counter = Counter()
                for i in indices[pop]:
                    hap1 = "".join(variants[vid]["calls"][i][0] for vid in ids)
                    hap2 = "".join(variants[vid]["calls"][i][1] for vid in ids)
                    counter[hap1] += 1
                    counter[hap2] += 1

                expected = 2 * len(indices[pop])
                if sum(counter.values()) != expected:
                    raise ValueError(f"Chromosome-count mismatch: {block_id}")
                counts[pop] = counter

            combined = Counter()
            for counter in counts.values():
                combined.update(counter)

            ranked = sorted(combined, key=lambda h: (-combined[h], h))
            hap_ids = {
                hap: f"{block_id}_H{rank:04d}"
                for rank, hap in enumerate(ranked, 1)
            }

            for hap in ranked:
                frequencies.writerow([
                    gene, block_id, hap_ids[hap], hap, combined[hap],
                    *[counts[pop][hap] for pop in pops],
                    *[counts[pop][hap] / (2 * len(indices[pop]))
                      for pop in pops]
                ])

            for pop in pops:
                denominator = 2 * len(indices[pop])
                frequency_sum = sum(
                    counts[pop][hap] / denominator for hap in ranked
                )
                if abs(frequency_sum - 1) > 1e-10:
                    raise ValueError(f"Frequencies do not sum to 1: {block_id}")

                top = min(
                    counts[pop],
                    key=lambda hap: (-counts[pop][hap], hap)
                )
                summaries.writerow([
                    gene, block_id, pop,
                    len(indices[pop]), denominator, len(counts[pop]),
                    hap_ids[top], counts[pop][top] / denominator
                ])

            print(
                f"PASS: {block_id}: {len(ids)} markers; "
                f"{len(ranked)} observed haplotypes; "
                "all five population denominators verified.",
                flush=True
            )

print("\nHAPLOTYPE FREQUENCY CHECKS PASSED.")
print(f"Tables saved in: {outdir}")
print("Every population frequency distribution sums to 1.")
print("Primary datasets and block reports unchanged.")
