"""Prepare a separate, byte-preserving R3 candidate archive; no model fitting."""
from pathlib import Path
import ast, hashlib, json, shutil, csv

ROOT=Path(__file__).resolve().parents[1]
OUT=Path('C:/Users/parth/Documents/Codex/R3_2026_12_06')
REPO=Path('C:/GitHub/BRCA-regional-population-genomics')
PROJECT=Path('C:/BRCA_November2026')
records=[]
def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def add(p,dest,role,include=True):
    r=dict(source_path=str(p.resolve()),bytes=p.stat().st_size,sha256=digest(p),role=role,packaged_path=dest if include else None)
    if include:
        q=OUT/dest;q.parent.mkdir(parents=True,exist_ok=True)
        with p.open('rb') as src,q.open('wb') as dst:shutil.copyfileobj(src,dst)
        assert digest(q)==r['sha256']
    records.append(r)
def write(name,text):
    p=OUT/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_text(text,encoding='utf-8')

OUT.mkdir(parents=True,exist_ok=True)
for p in sorted(REPO.rglob('*')):
    if p.is_file() and '.git' not in p.relative_to(REPO).parts:
        add(p,'original_archive/'+p.relative_to(REPO).as_posix(),'historical reference archive')
scripts=['brca_matched_markers','prepare_ld_control','run_ld_matched','bootstrap_matched_markers','bootstrap_ld_matched','check_matched_marker_results','prepare_ranking_controls','run_ranking_controls','audit_ranking_results','prepare_training_ascertainment','run_training_ascertainment','check_ascertainment_results','run_repeated_splits','check_repeated_splits','prepare_repeated_controls','run_repeated_controls','check_repeated_controls','summarise_panel_maf_ld','report_panel_maf_ld','audit_pedigree_provenance','verify_primary_interval_contrasts','update_figure3_paired','figure3_regular_weight','update_controlled_ranking_figures','package_revision_r3']
for s in scripts:
    p=ROOT/'work'/f'{s}.py';ast.parse(p.read_text(encoding='utf-8-sig'));add(p,'revision/work/'+p.name,'revision source; original bytes preserved')
base=ROOT/'outputs/Matched_Markers_2026_12_03_v2'
excluded={'.joblib','.ubj','.pgen','.pvar','.psam','.raw','.vcor'}
for p in sorted(base.rglob('*')):
    if not p.is_file():continue
    include=p.suffix not in excluded
    # Binary genotype caches must be located, not redistributed as ranking arrays.
    if p.suffix=='.npz' and any(x in p.name.lower() for x in ['dosage','genotype','cache']):include=False
    add(p,'revision/outputs/Matched_Markers_2026_12_03_v2/'+p.relative_to(base).as_posix(),'revision run output or input',include)
for name in ['Primary_Interval_Contrasts_2026_12_05','Pedigree_Audit_2026_12_05','Controlled_Ranking_Figures_2026_12_06']:
    for p in sorted((ROOT/'outputs'/name).rglob('*')):
        if p.is_file():add(p,'revision/outputs/'+name+'/'+p.relative_to(ROOT/'outputs'/name).as_posix(),'saved internal check or display output')
for folder in ['metadata','scripts']:
    for p in sorted((PROJECT/folder).rglob('*')):
        if p.is_file() and p.suffix.lower() in {'.json','.tsv','.txt','.ped','.py','.sh'}:
            add(p,'project_provenance/'+folder+'/'+p.relative_to(PROJECT/folder).as_posix(),'project source or pedigree provenance')
submission=PROJECT/'BMJCCGC'
for p in [submission/'Final_Version_05_12_2026.docx',submission/'Supplementary Figures S1-S3.docx',*sorted((submission/'Sup_Fig_Tables').glob('Supplementary_Table_S*.xlsx'))]:
    if p.exists():add(p,'submission_snapshot/'+p.name,'current submission snapshot; not a newly regenerated output')
for folder in [submission/'figures',submission/'Sup_Fig_Tables/supp_fig_additional']:
    for p in sorted(folder.glob('*')):
        if p.is_file() and p.suffix.lower() in {'.pdf','.png','.txt'}:add(p,'submission_displays/'+folder.name+'/'+p.name,'existing display snapshot; reconciliation pending')
manifest=dict(status='candidate package; not a release or independent audit',date='2026-12-06',records=records,
    exclusions='Model binaries and genotype/LD inputs are located by absolute path and SHA256 rather than copied. Existing policies preserve additional upstream input hashes and paths.',
    independence='Internal packaging and checks only. Independent human verification remains outstanding.')
write('source_manifest.json',json.dumps(manifest,indent=2)+'\n')
write('README.md','''# R3 revision candidate package — 6 December 2026

This is a separate local review package, not a published release. The GitHub clone is unchanged.

- `original_archive/`: existing repository contents, preserved byte for byte; its October validation statements are historical.
- `revision/work/`: revision analysis and checking scripts, preserved without changing historical policies.
- `revision/outputs/`: saved matched panels, predictions, per-fold ranked lists, SHAP importance summaries, allocations, eligibility, policies, bootstrap weights and derived summaries.
- `project_provenance/`: project scripts, input records and pedigree metadata/construction.
- `submission_snapshot/` and `submission_displays/`: current files for reconciliation, not outputs regenerated during packaging.
- `source_manifest.json`: original paths, exact bytes, hashes and packaged locations; omitted model/genotype files remain explicitly located.

This package contains several linked runs, not a single newly executed raw-to-final run. Original reference, training-only ascertainment and repeated controlled designs must remain distinguished. Frozen settings, candidate-universe intersections and fixed explanation families are recorded in the policies. Native TreeSHAP training covers vary by refit.

Do not run historical plotting scripts as a final revision figure workflow: the original archive redraws the old comparison. The revision figure builder retains local Windows font/source-PDF and workbook dependencies. See REPRODUCTION.md and VERIFICATION_STATUS.md.

Participant identifiers are public 1000 Genomes identifiers. This candidate includes local paths and submission snapshots for private review; it is not automatically suitable for public upload. No Git commit, tag, upload or independent audit has been performed.
''')
write('REPRODUCTION.md','''# Recorded execution commands

Run in Ubuntu/WSL with the recorded ML environment and exact project inputs. These are provenance commands, not a tested portable one-command rerun. Existing policies fingerprint source paths and script bytes: moving scripts or changing roots can reject checkpoints. Use a fresh output directory for a raw rerun; do not overwrite the completed analysis. Original upstream preparation is documented in original_archive/docs/RUN_ORDER.md.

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
''')
write('VERIFICATION_STATUS.md','''# Verification status

## Performed in this packaging step
- Parsed packaged revision Python sources.
- Calculated SHA256 and file size for each listed source; checked copied bytes against source.
- Preserved the historical archive and revision outputs without refitting or changing source runs.

## Recorded earlier internal checks
Saved verification records document pedigree reconstruction, paired contrasts, run completion, model metrics, SHAP additivity, fixed explanation identities and display/source comparisons. They are evidence of their stated scope, not an independent technical audit. Script docstrings using "independent" describe a separate calculation, not an independent reviewer.

## Outstanding before final release
- Execute a targeted numerical verifier against this packaged copy and document exact coverage and failures.
- Reconcile current S6 and all final figures/tables with this package, including current captions and numbers.
- Review upstream exact input locations and environment completeness; no clean raw-to-final rerun has occurred here.
- Have a person independent of pipeline development verify the primary paired accuracy/macro-F1 contrasts, matched-count/LD findings, chance-adjusted and LD-grouped ranking results.
- Record reviewer, date, commands, software, source hashes and outcomes. Do not claim this review before it occurs.
- Once reconciliation is complete, choose the final code commit/release and identify it in manuscript and response. Package currently remains a candidate.
''')
# Package-integrity tool is deliberately standard-library-only and read-only.
write('verify_package.py','''from pathlib import Path
import hashlib,json
r=Path(__file__).resolve().parent
m=json.loads((r/'source_manifest.json').read_text(encoding='utf-8'))
n=0
for x in m['records']:
 if x['packaged_path']:
  p=r/x['packaged_path']; h=hashlib.sha256()
  with p.open('rb') as f:
   for b in iter(lambda:f.read(1048576),b''):h.update(b)
  assert p.stat().st_size==x['bytes'] and h.hexdigest()==x['sha256'],str(p)
  n+=1
print('PASS: packaged source bytes and sizes:',n)
print('Scope: package integrity only; not scientific replication or independent audit.')
''')
write('packaging_summary.json',json.dumps(dict(files=len(records),copied=sum(r['packaged_path'] is not None for r in records),located_only=sum(r['packaged_path'] is None for r in records),copied_bytes=sum(r['bytes'] for r in records if r['packaged_path']),independent_verification='outstanding'),indent=2)+'\n')
print((OUT/'packaging_summary.json').read_text())

