# December revision — independent verification pending

This directory contains the revision code and selected saved outputs for the count-matched, LD-controlled, training-only ascertainment and repeated-allocation analyses. It complements the original reference archive at the repository root.

Independent reviewer verification has NOT occurred. Internal numerical checks recalculated 3,150 controlled fit metrics, 4,450 stability conditions and eight principal paired original/training-only contrasts. No new model fitting or clean raw-to-final rerun is claimed by this repository update.

`source_manifest.json` identifies exact copied files and hashes; original policies retain upstream genotype input hashes, paths, software and frozen settings. `project_provenance/metadata/` identifies pedigree construction, sample IDs and allocations. Fitted model binaries and raw genotype exports are excluded. Participant-level predictions and per-fold ranked lists are retained under outputs; bootstrap arrays include shared family weights.

Use `python verify_packaged_contrasts.py --package .` and `python verify_controlled_results.py` from the repository root for the targeted numerical checks. See docs/REPRODUCTION.md for model-run provenance and limitations. Several scripts preserve original local paths; this is not a tested portable raw-to-final workflow. Numerical verifiers write JSON results on a review copy.

The current evidence links several defined source runs, not one new raw-to-final execution. Original cohort-wide reference analyses, training-only sensitivities and repeated controlled analyses must remain distinguishable. Overlapping allocations are not independent replication; LD groups are not independent causal signals. Fixed explanation participants do not fix native TreeSHAP training-cover references.

The private review ZIP, manuscript/workbook snapshots, correspondence and reviewer-request email are not uploaded. Preliminary original-count and ranking-control run outputs are not duplicated here; their scripts are retained as development provenance. Full final repeated-controlled and training-only results support the revised manuscript.

After independent review and any required corrections, create a final release and cite its exact commit/tag in the manuscript. This update is not that final submission release.

## Current publication reporting

The missing Figure 1 and S6 worksheet-building sources are now included in
`work/build_figure1_revision_controls.py` and `work/s6_update/`. For saved-result
rebuilds use the explicit commands and dependencies in `reporting/README.md`.
`reporting/rebuild_s6.py` regenerates the seven controlled value blocks from
typed payloads while retaining the source layout. Its output was reconciled
against all 23 submitted worksheets (448,046 compared cells; no differences).
`reporting/rebuild_figure1.py` redirects output/font paths; its rendered page
matched the saved Figure 1. Neither command reruns model fitting or provides
independent reviewer verification. No submitted workbook/manuscript was changed.

The saved-result Figure 3/S3 wrapper is now
`reporting/rebuild_figure3_s3.py`. It uses packaged source artwork and rebuilds
its S6 input, removing the fixed project/workbook paths. The supplied font
directory remains explicit; fonts are not redistributed. Rebuilt Figure 3 and
both S3 pages matched the saved images. These reporting commands do not make the
full genomic workflow a tested portable raw-to-final pipeline.
