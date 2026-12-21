# Publication reporting builders

These commands regenerate saved-result reporting, not the underlying genotype
analysis, model fitting or SHAP calculations. Run from the repository root and
write to a fresh directory outside `revision/reporting/assets`.

## Rebuild Supplementary Table S6

Install `lxml`; install `openpyxl` as well for the optional comparison:

```bash
python revision/reporting/rebuild_s6.py --out generated/Supplementary_Table_S6.xlsx
python revision/reporting/rebuild_s6.py --out generated/S6_checked.xlsx --check /path/to/submitted/Supplementary_Table_S6.xlsx
```

The public layout template retains original reference summaries, public sample
assignments, pedigree reporting, headers and formatting. Seven controlled-data
blocks are empty in that template and are rebuilt from the exact typed payloads
and cell-location records. The payloads correspond to the saved analytical
outputs already under `revision/outputs/Matched_Markers_2026_12_03_v2`.
This is not a fresh statistical analysis. The builder preserves the source ZIP
parts apart from the controlled data cells, and never overwrites an input file.
The supplied template includes the corrected source-provenance location.

## Rebuild Figure 1

Install `reportlab`, `pypdf`, `pypdfium2` and `Pillow`:

```bash
python revision/reporting/rebuild_figure1.py --out generated/figure1 --font-dir C:/Windows/Fonts
```

The supplied font directory must contain `arial.ttf` and `ariali.ttf`. These fonts
are not redistributed. A non-Windows reviewer may supply a lawfully available
directory containing these faces. The wrapper redirects output/font paths in
memory; the preserved builder remains unchanged. The recorded controlled counts
are checked against the packaged preparation-completion file. PDF byte hashes
may differ because PDF creation metadata changes; compare the rendered page.

## Historical worksheet construction

`revision/work/s6_update/` contains the original extraction, spreadsheet-authoring,
OOXML packaging and verification code. The original JavaScript builder used a
host-specific `@oai/artifact-tool` installation; it is retained as provenance,
not presented as a generally installable dependency. Payloads, location maps,
donor sheets and package maps are retained in `assets/`. Use the portable Python
rebuild command above for the final saved reporting instead of executing the
historical staged builders against an already completed workbook.

## Rebuild revised Figure 3 and Supplementary Figure S3

Install `reportlab`, `pypdf`, `pypdfium2`, `Pillow`, `openpyxl` and `lxml`:

```bash
python revision/reporting/rebuild_figure3_s3.py --out generated/figure3_s3 --font-dir C:/Windows/Fonts
```

This wrapper uses the packaged paired-contrast source PDF in `assets/` and
rebuilds its S6 input from the packaged typed payloads. It redirects the
historical builder's Windows project path, source-PDF path and output path in
memory, without changing the archived builder or the fitted results. Only the
font directory remains an explicit external input, as for Figure 1. Source
artwork is fingerprinted in `assets/figure3_source_provenance.json`.

The command produces revised Figure 3, the two-page S3 PDF, both S3 PNG pages,
captions, plotted estimates and a verification record. Rebuilt Figure 3 and both
S3 page images matched the saved figures pixel-for-pixel. PDF byte hashes can
differ because creation metadata changes. No model was refitted.

The preserved source builder remains in
`revision/work/update_controlled_ranking_figures.py`; prefer the wrapper above.
The root `tools/plot_reference_figures.py` redraws historical reference figures,
not the revised controlled Figure 3/S3.

Internal rebuild/value checks do not constitute independent reviewer verification.
