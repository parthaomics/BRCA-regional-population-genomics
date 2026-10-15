# Historical execution order

The numbered filenames are the execution history, including diagnostic stages.
They should not be replaced with newly invented code inferred from tables.
Inspect each script before executing it; scripts stop when expected counts or
provenance differ. Bash stages invoke additional inline Python checks.

| Stages | Purpose | Key prerequisites |
|---|---|---|
| 01-02 | Download release; preparation pilot | Phase 3 panel, reference FASTA and directories |
| 03-06 | Normalise, import, missingness and initial QC | bcftools 1.22; PLINK2 a.6.9 |
| 07-11 | Pedigree review and primary-cohort filtering | Recorded pedigree and population panel |
| 12-18 | Population lists and HWE diagnostics | Selected cohort and primary chromosome PGENs |
| 19-26 | Regional inventories, frequencies, FST and sensitivities | Frozen interval definitions |
| 27-29 | Population LD and distance summaries | PLINK2; unphased r2; MAC 1 |
| 30-36 | Gene blocks and source-phased haplotypes | PLINK 1.9; source-phased VCFs |
| 37-44 | Annotation input and VEP | Release-116 cache/reference and software |
| 45-47 | ClinVar exact matching | Historical 4 October 2026 snapshot |
| 48-49 | ENCODE overlap | Registry V4 source files |
| 50-54 | GTEx matching and gene-name mapping | GTEx v8 six tissues; GENCODE v26 |
| 55-58 | gnomAD source inspection and exact matching | Genomes v4.1; execute 56b after 56 |
| 59 | Integrated annotations | All independently reconciled sources |
| 60-63 | PCA, pruning sensitivity and report | 50-variant and 500-kb pruning |
| 64-65 | Family grouping and fixed splits | Pedigree and selected-cohort labels |
| 66-67 | Unpruned ALT dosage export and checks | Original 877/20,943 variant inventories |
| 68 | Historical environment setup | Prefer locked environment for reproduction |
| 69-70 | Training-only CV and frozen selections | Do not use test results for tuning |
| 71-72 | Frozen evaluation and group bootstrap | Exact saved family split; 10,000 replicates |
| 73-74 | Held-out TreeSHAP and annotation verification | Frozen models; native exact contributions |
| 75-76 | Training-fold refits and stability | Original folds and selected configurations |
| 77 | Representative and supplementary candidates | Training rankings; annotations contextual |

From the original project root, example commands are:

```bash
bash scripts/19_extract_BRCA_regions.sh
software/ML_venv/bin/python scripts/69_training_only_CV.py
software/ML_venv/bin/python scripts/70_verify_CV_results.py
```

Copy the recovered `analysis_scripts/*` into the project's `scripts/` directory
only in a fresh workspace after reviewing them. Run `.sh` files with Bash and
`.py` files with the appropriate Python interpreter. Steps 69 onward require the
recorded ML environment. Step 63 needs the reporting dependencies as well.

There is intentionally no automatic run-all command: prerequisite reference
preparation includes historical manual operations, download steps can install
software or overwrite files, and checkpoints fingerprint the original paths,
scripts and inputs. Reusing historical checkpoints after changes is invalid.

The original scripts retain their original names and comments for provenance.
`ALL_ANALYSIS_CODE.txt` is for reading; execute the individual source files.
