from pathlib import Path
import csv
from collections import Counter

project = Path("/mnt/c/BRCA_October26")
summary_path = project / "tables/gene_block_sensitivity_summary.tsv"
details_path = project / "tables/gene_block_details.tsv"

with summary_path.open("w", newline="") as sh, \
     details_path.open("w", newline="") as dh:

    summary = csv.writer(sh, delimiter="\t")
    details = csv.writer(dh, delimiter="\t")

    summary.writerow([
        "gene", "population", "analysis",
        "polymorphic_input_variants",
        "blocks", "unique_variants_in_blocks",
        "longest_block_bp",
        "blocks_with_same_position_markers",
        "positions_shared_between_blocks"
    ])
    details.writerow([
        "gene", "population", "analysis", "block_number",
        "chromosome", "start", "end", "span_bp",
        "markers", "unique_positions",
        "same_position_marker_count", "variant_IDs"
    ])

    for gene in ("BRCA1", "BRCA2"):
        for pop in ("AFR", "AMR", "EAS", "EUR", "SAS"):
            for analysis in ("SNP_indel", "SNP_only"):
                base = project / "analysis/haplotypes"
                if analysis == "SNP_only":
                    base = base / "SNP_only"

                prefix = f"{gene}_gene_{pop}"
                bim = base / "input" / f"{prefix}.bim"
                report = base / "blocks" / f"{prefix}.blocks.det"

                positions = {}
                with bim.open() as handle:
                    for line in handle:
                        fields = line.split()
                        vid = fields[1]
                        if vid in positions:
                            raise ValueError(f"Duplicate ID in {bim}: {vid}")
                        positions[vid] = (fields[0], int(fields[3]))

                block_count = longest = same_position_blocks = 0
                all_ids = set()
                position_membership = Counter()

                with report.open() as handle:
                    header = handle.readline().split()
                    if header[:6] != [
                        "CHR", "BP1", "BP2", "KB", "NSNPS", "SNPS"
                    ]:
                        raise ValueError(f"Unexpected header in {report}")

                    for line in handle:
                        if not line.strip():
                            continue
                        fields = line.split()
                        chrom = fields[0]
                        start, end = int(fields[1]), int(fields[2])
                        marker_count = int(fields[4])
                        ids = fields[5].split("|")

                        if len(ids) != marker_count or len(set(ids)) != len(ids):
                            raise ValueError(f"Marker-count mismatch in {report}")

                        marker_positions = [positions[vid] for vid in ids]
                        if any(
                            c != chrom or not start <= pos <= end
                            for c, pos in marker_positions
                        ):
                            raise ValueError(f"Coordinate mismatch in {report}")

                        unique_positions = set(marker_positions)
                        repeated = marker_count - len(unique_positions)
                        span = end - start + 1

                        block_count += 1
                        longest = max(longest, span)
                        same_position_blocks += int(repeated > 0)
                        all_ids.update(ids)
                        position_membership.update(unique_positions)

                        details.writerow([
                            gene, pop, analysis, block_count,
                            chrom, start, end, span,
                            marker_count, len(unique_positions),
                            repeated, "|".join(ids)
                        ])

                shared = sum(n > 1 for n in position_membership.values())
                summary.writerow([
                    gene, pop, analysis, len(positions),
                    block_count, len(all_ids), longest,
                    same_position_blocks, shared
                ])

                print(
                    f"{gene}\t{pop}\t{analysis}\t"
                    f"blocks={block_count}\t"
                    f"longest_bp={longest}\t"
                    f"blocks_with_same_position_markers={same_position_blocks}\t"
                    f"shared_positions={shared}",
                    flush=True
                )

print("\nBLOCK SUMMARY CHECKS PASSED.")
print(f"Summary: {summary_path}")
print(f"Details: {details_path}")
print("Input counts precede the block procedure's MAF >=5% restriction.")
print("Same-position markers are diagnostic flags, not proven errors.")
print("Haplotype frequencies remain pending.")
