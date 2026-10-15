# Validation performed for this archive

Prepared 15 October 2026 against `Final_Version_15_10_2026.docx` and the supplied
five supplementary workbooks. Submission-file fingerprints are recorded in
`provenance/submission_materials.json`.

## Passed

- All 78 numbered analysis scripts match the recovered project sources byte for
  byte. All recovered and newly supplied Python sources parse successfully.
- Original stage 64 was rerun on the saved public pedigree and sample records.
  Family groups, edge tables and group summaries were reproduced byte for byte.
- Original stage 65 was rerun: the 2,503 sample assignments, 2,002/501 allocation
  and five validation folds were reproduced byte for byte.
- Original stage 70 was rerun against the project data, verifying recorded input
  hashes, 120 CV checkpoints, 24 configurations and 12 frozen selections.
- The independent standard-library audit recomputes prediction metrics from
  6,012 saved participant predictions, and top-50 recurrence/Jaccard values from
  43,640 saved per-variant fold-ranking rows. All four metrics for each of the
  12 models and all 60 pairwise fold overlaps reconcile.
- Saved pairwise FST values reproduce their descriptive means/medians/ranges.
  These checks do not recalculate FST from genotypes.
- Haplotype frequencies reconcile to chromosome counts for 20 distinct marker
  sets across all five super-populations. This does not re-estimate phase.
- The workbook audit reconciles S1A intervals/counts, S1B population counts and
  S1C FST estimates, all eight data worksheets in S3, all 20,943 integrated S4
  records, and the listed numerical S5 worksheets (including 529 candidate
  evidence rows) to the saved analysis tables. It prints the exact coverage.
- The portable plotting script executed successfully, creating vector PDF and
  300-dpi PNG versions of Figure 2, Figure 3 and Figures S1-S3. The layouts were
  inspected visually. These are numeric reproductions, not pixel-identical
  duplicates of the manually arranged submission figures.

## Not established by these checks

- A clean raw-to-final rerun has not been performed in this packaging session.
  WSL execution was attempted but denied by the environment (`Wsl/E_ACCESSDENIED`).
  Bash runtime checks, genotype decoding, model refitting and fresh downloads
  were therefore not repeated here.
- All 10,000 bootstrap draws, TreeSHAP arrays and 30 stability refits were not
  regenerated. Saved checkpoints/results are distinguished from new execution.
- Not every cell of every submitted workbook was audited. S2's compact layout,
  S4 summary prose, selected S5 presentation worksheets and workbook formatting
  are not covered by the generic cell-comparison utility.
- Some initial reference preparation and manual submission formatting were not
  saved as executable code. Historical reporting builders have local paths and
  a dependency on the original spreadsheet-authoring runtime. These gaps are
  documented in `INPUTS_AND_ENVIRONMENT.md` rather than filled with guesses.
- A pip version freeze is not an OS/container lock or archived wheel store.
  Exact numerical equivalence across future software/hardware is not promised.

This is a source archive with substantial numerical verification. It must not
be described as a certified, fully rerun or guaranteed 100% reproducible pipeline.

## Commands

```bash
python tools/verify_reference_results.py
python -m pip install -r environment/requirements-figure-tested.txt
python tools/plot_reference_figures.py --out generated/figures
```

To compare supplied workbooks after installing openpyxl:

```bash
python tools/check_submission_tables.py --supplementary-dir /path/to/Sup_Fig_Tables
```

The package SHA256 manifest fixes archived bytes. If files are intentionally
edited, keep the original release and create a new manifest/release; a checksum
mismatch is expected for modified files. `.gitattributes` disables newline
conversion so Git preserves historical checksums.
