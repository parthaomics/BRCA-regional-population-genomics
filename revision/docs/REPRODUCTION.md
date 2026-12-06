# Recorded execution commands

Run in Ubuntu/WSL with the recorded ML environment and exact project inputs. These are provenance commands, not a tested portable one-command rerun. Existing policies fingerprint source paths and script bytes: moving scripts or changing roots can reject checkpoints. Use a fresh output directory for a raw rerun; do not overwrite the completed analysis. Original upstream preparation is documented in docs/RUN_ORDER.md.

```bash
PY=/mnt/c/BRCA_November2026/software/ML_venv/bin/python
PROJECT=/mnt/c/BRCA_November2026
WORK=/mnt/c/Users/parth/Documents/Codex/2026-10-07/co/work
ANALYSIS=/mnt/c/Users/parth/Documents/Codex/2026-10-07/co/outputs/Matched_Markers_2026_12_03_v2
# Original-count matched panels (prepare, pilot, then run):
"$PY" "$WORK/brca_matched_markers.py" --project "$PROJECT" --out "$ANALYSIS" --stage run
"$PY" "$WORK/prepare_ld_control.py" --project "$PROJECT" --analysis "$ANALYSIS" --execute
"$PY" "$WORK/run_ld_matched.py" --project "$PROJECT" --analysis "$ANALYSIS" --execute
"$PY" "$WORK/prepare_ranking_controls.py" --project "$PROJECT" --analysis "$ANALYSIS" --execute
"$PY" "$WORK/run_ranking_controls.py" --project "$PROJECT" --analysis "$ANALYSIS" --stage run
"$PY" "$WORK/prepare_training_ascertainment.py" --project "$PROJECT" --analysis "$ANALYSIS" --execute
"$PY" "$WORK/run_training_ascertainment.py" --project "$PROJECT" --analysis "$ANALYSIS" --stage run
"$PY" "$WORK/check_ascertainment_results.py" --project "$PROJECT" --analysis "$ANALYSIS"
"$PY" "$WORK/run_repeated_splits.py" --project "$PROJECT" --analysis "$ANALYSIS" --stage run
"$PY" "$WORK/prepare_repeated_controls.py" --project "$PROJECT" --analysis "$ANALYSIS" --execute
"$PY" "$WORK/run_repeated_controls.py" --project "$PROJECT" --analysis "$ANALYSIS" --stage run
"$PY" "$WORK/check_repeated_controls.py" --analysis "$ANALYSIS"
"$PY" "$WORK/summarise_panel_maf_ld.py" --project "$PROJECT" --analysis "$ANALYSIS" --stage run
```

The last verification/summarisation commands write outputs; independently check on a copy. For a numerically targeted review use saved participant predictions, shared family-bootstrap weights, full_ranked_lists.tsv, panel_variants.tsv and the exact eligible universes. Inspect script --help before execution. Windows-specific pedigree and display checks retain their original hard-coded source locations; these limitations are explicit rather than silently rewriting code.
