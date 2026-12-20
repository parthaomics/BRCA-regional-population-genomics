> **Revision update — 6 December 2026: independent verification pending.**
> The December revision code and saved controlled-analysis outputs are in [`revision/`](revision/README.md).
> The reference archive below describes the original analyses, not all revised results.
> Internal checks do not constitute independent reviewer verification. No final submission release has been declared.
> The old figure-regeneration command redraws reference figures; it is not the current controlled Figure 3/S3 workflow.

# BRCA regional population genomics analysis

Analysis code accompanying the study of genomic interval definition, population
differentiation, classification performance and variant-ranking reproducibility
at BRCA1 and BRCA2 using high-coverage GRCh38 1000 Genomes data.

## Contents

- `analysis_scripts/`: original numbered Python and Bash scripts recovered from
  the project. These copies are byte-identical to the source files at packaging.
- `provenance/metadata/`: recorded source URLs, checksums, public sample metadata,
  family grouping and the exact training/test/fold allocation.
- `reference_results/`: selected saved results, predictions and PCA coordinates
  for independent numerical verification. These are reference outputs, not newly
  computed genotypes or model fits.
- `tools/`: repository verification and portable figure regeneration.
- `historical_reporting/`: recovered presentation builders, with their original
  host paths and dependencies documented rather than concealed.
- `docs/`: execution order, inputs, result mapping and reproducibility limits.
- `environment/`: the recorded ML environment and a separate reporting list.
- `ALL_ANALYSIS_CODE.txt`: a readable combined copy of the numbered source files.

## Quick verification without downloading genotypes

From this repository directory, using Python 3.10 or newer:

```bash
python tools/verify_reference_results.py
```

This uses only the Python standard library. It checks the packaged file hashes,
family boundaries, fold sizes, CV selection, saved prediction metrics and
training-fold top-50 overlap. It does not refit models or recreate input genotypes.

## Regenerate data figures

Install ReportLab and pypdfium2 in a separate reporting environment, then run:

```bash
python tools/plot_reference_figures.py --out generated/figures
```

This redraws Figure 2, Figure 3 (including panel e), and Supplementary Figures
S1-S3 from saved coordinates, predictions, confidence intervals and rankings.
The numerical sources are retained; the regenerated layout is not claimed to be
pixel-identical to the submitted artwork. Figure 1 is a schematic workflow.

## Recompute the original analysis

Read `docs/RUN_ORDER.md` and `docs/INPUTS_AND_ENVIRONMENT.md` first. The original
scripts target Bash/Linux in WSL and the fixed root `/mnt/c/BRCA_October26`.
They are not a portable one-command workflow. Do not run them over a completed
project: some stages replace outputs, install packages or download large files.
Use a fresh, separately backed-up analysis workspace, obtain the exact recorded
inputs, and run stages in order. The original root can be provided by an
appropriate Linux mount or symlink; inspect paths before executing.

The saved 68 environment-setup script installs currently available wheels. For a
historical reproduction, use the recorded Python 3.14.4 environment and
`environment/requirements-ml-recorded.txt` instead of letting dependencies float.
Pre-ML analyses also require bcftools, PLINK2, PLINK 1.9 and VEP; see the input
documentation. Do not replace the original dated resources with current releases.

## Interpretation and validation status

The analyses concern a fixed common-variant inventory. Genomic inventories were
ascertained before the ML split. Pedigree grouping is not proof of unrelatedness.
Bootstrap intervals are conditional on fixed models and the split; overlapping
training folds do not provide independent validation. Regulatory annotations and
SHAP importance do not establish causal alleles, pathogenicity or cancer risk.

See `docs/VALIDATION.md` for checks actually performed and those not performed.
`tools/check_submission_tables.py` additionally compares the supplied workbooks
with the archived records; it requires openpyxl. Upload instructions are in
`docs/GITHUB_UPLOAD.md`.
No raw-to-final rerun or claim of 100% reproducibility is implied by this archive.

## Availability, attribution and licensing

Raw genotype and annotation downloads are not redistributed. Public 1000 Genomes
sample identifiers and selected derived outputs are included to fix sample
membership and validate calculations. Follow each source's citation and data-use
terms. A source list is supplied in the recorded metadata.

No software license is assigned by this packaging step. The authors must choose
and approve a license and add the final publication citation/DOI before release.
Source history and assistance should be described accurately in any disclosures
required by the journal; this package makes no claim of unaided authorship.
