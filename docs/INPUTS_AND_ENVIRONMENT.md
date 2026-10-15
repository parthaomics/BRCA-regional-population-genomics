# Inputs and recorded environment

## Frozen data sources

- High-coverage GRCh38 1000 Genomes phased release 20220422_3202_phased_SNV_INDEL_SV,
  chromosomes 13 and 17. URLs and source checksums are in `provenance/metadata/`.
- Original 2,504 Phase 3 population panel, then exclusion of NA20318; retain
  NA20317. Public source metadata and the exact 2,503-person split are included.
- Chromosome-specific hg38 FASTA files named `reference/chr13.fa` and
  `reference/chr17.fa`, with faidx indexes. These files were required before
  stage 02. Their original download/preparation commands were not recovered as
  a numbered script. Do not silently substitute sequences: normalization must
  stop on REF mismatch, and exact input identity still requires verification.
- Gene definitions: RefSeq RS_2025_08; intervals are in
  `provenance/metadata/BRCA_window_definitions.tsv`.
- VEP 116.2, release-116 GRCh38 cache (GENCODE 50) and Ensembl reference.
  Recorded software commit and cache/reference source checksums are included.
- ClinVar GRCh38 snapshot 2026-10-04. Original download scripts can retrieve a
  moving URL: use the dated input and verify its recorded checksum instead.
- ENCODE SCREEN Registry V4 cCRE files (eight classes).
- GTEx v8 significant cis-eQTL files: Breast_Mammary_Tissue, Ovary, Prostate,
  Pancreas, Whole_Blood and Testis; exact GENCODE v26 ID mapping.
- gnomAD genomes v4.1 GRCh38; regional extracts include a 10-kb buffer.

The original panel/cohort lists, interval file, source URL/checksum records and
sample allocations are provided as metadata, not regenerated from memory.
Metadata hashes record historical files; they do not prove future downloads are
unchanged. Obtain restricted or licensed resources directly under source terms.

## Tools

The original system was WSL2 Linux x86_64. bcftools 1.22, PLINK2
v2.0.0-a.6.9 AVX2 (29 January 2025), PLINK v1.9.0-b.7.7 and VEP 116.2 were used.
Bash, GNU coreutils, awk, gzip, wget/curl, samtools/tabix, Git and Perl dependencies
are also needed. Binary tools are not bundled. Version text is retained wherever
it was recovered; a complete OS/container lock was not available.

ML ran in Python 3.14.4. The full pip freeze is in
`environment/requirements-ml-recorded.txt`, including NumPy 2.5.3,
scikit-learn 1.9.1 and XGBoost 3.4.1. Example, once the correct Python is installed:

```bash
python3.14 -m venv software/ML_venv
software/ML_venv/bin/python -m pip install -r environment/requirements-ml-recorded.txt
```

This is a version freeze, not a wheel-hash lock or guarantee that historical
wheels remain available. Keep threads at four as in the scripts. Native exact
TreeSHAP uses XGBoost, without requiring the Python `shap` package.

## Recovered reporting builders

Historical `.mjs` builders use `@oai/artifact-tool`, originally provided by the
authoring runtime. They are archived for transparency and are not a claim of an
independently installable public workbook pipeline. Python reporting builders
also contain original host paths. The portable plotting script reproduces
the five data figures from saved numeric sources; it does not reconstruct
every submitted workbook's formatting or the workflow schematic.

## Missing historical preparation details

Panel retrieval/selection, chromosome FASTA acquisition/indexing, some directory
setup and final manual workbook editing were not all saved as numbered scripts.
Frozen metadata helps preserve inputs, but these gaps prevent a verified
one-command raw-to-submission reproduction claim. They are not filled with
guessed commands. Exact raw-input validation and a clean Linux end-to-end rerun
are required before claiming complete computational reproduction.
