"""Prepare a typed, source-checked filtering worksheet and scoped builders."""
from pathlib import Path
import csv,json,hashlib,shutil,re
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'outputs/S6_Filtering_Update_2026_12_05';OUT.mkdir(exist_ok=True)
SRC=Path(r'C:\BRCA_November2026\BMJCCGC\Sup_Fig_Tables\Supplementary_Table_S6.xlsx')
BASE=ROOT/'outputs/Matched_Markers_2026_12_03_v2/training_ascertainment/sensitivity'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
backup=OUT/'Supplementary_Table_S6_original_backup.xlsx'
if backup.exists():assert sha(backup)==sha(SRC),'Destination changed since backup'
else:shutil.copyfile(SRC,backup)
complete=json.loads((BASE/'ASCERTAINMENT_COMPLETE.json').read_text())
assert sha(BASE/'metrics.tsv')==complete['metrics_sha256']
assert sha(BASE/'policy.json')==complete['policy_sha256']
policy=json.loads((BASE/'policy.json').read_text())
assert sha(BASE/'partition_feature_counts.tsv')==policy['feature_counts_sha256']
verified=BASE/'verification_bootstrap'
v=json.loads((verified/'COMPLETE.json').read_text())
for name,expected in v['output_sha256'].items():assert sha(verified/name)==expected,name
bp=json.loads((verified/'policy.json').read_text())
for name,expected in bp['predictions_sha256'].items():
 p=BASE/'fits'/name if not name.startswith('original/') else ROOT/'outputs/Matched_Markers_2026_12_03_v2/full_run/predictions'/name.removeprefix('original/')
 # Original prediction locations are audited by their completed verification.
 if not name.startswith('original/'):assert sha(p)==expected,name
def read(name):
 with (BASE/name).open(newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
counts=read('partition_feature_counts.tsv');metrics=read('metrics.tsv')
assert len(metrics)==72 and len(counts)==36
def section(title,headers,keys,records,kinds):
 rows=[]
 for r in records:
  rows.append([None if r[k]=='' else int(r[k]) if t=='int' else float(r[k]) if t=='float' else r[k] for k,t in zip(keys,kinds)])
 return dict(title=title,headers=headers,rows=rows,kinds=kinds,widths=[34 if t=='text' else 21 for t in kinds])
held=[r for r in metrics if r['partition']=='heldout']
s=[section('Held-out sensitivity performance',
 ['Dataset','Model','Retained predictors','Accuracy','Reference accuracy','Accuracy change','Macro F1','Reference macro F1','Macro F1 change'],
 ['dataset','model','retained_features','accuracy','original_accuracy','accuracy_minus_original','macro_F1','original_macro_F1','macro_F1_minus_original'],held,
 ['text','text','int']+['float']*6)]
s.append(section('Partition-specific variant eligibility',
 ['Dataset','Partition','Fitting participants','Evaluation participants','Pre-filtering candidates','Eligible variants','Reference variants','Shared variants','Newly eligible variants','Excluded reference variants'],
 list(counts[0]),counts,['text','text']+['int']*8))
s.append(section('All fitting-partition performance',
 ['Dataset','Partition','Model','Fitting participants','Evaluation participants','Eligible variants','Retained predictors','Accuracy','Reference accuracy','Accuracy change','Macro F1','Reference macro F1','Macro F1 change'],
 ['dataset','partition','model','fitting_samples','evaluation_samples','eligible_features','retained_features','accuracy','original_accuracy','accuracy_minus_original','macro_F1','original_macro_F1','macro_F1_minus_original'],metrics,
 ['text']*3+['int']*4+['float']*6))
cv=read('verification_bootstrap/CV_descriptive_summary.tsv')
s.append(section('Descriptive cross-validation means',
 ['Dataset','Model','Folds','Mean accuracy','Mean reference accuracy','Mean macro F1','Mean reference macro F1'],list(cv[0]),cv,['text','text','int']+['float']*4))
for file,title in [('paired_filtering_changes.tsv','Training-only minus cohort-wide filtering'),('paired_interval_contrasts.tsv','Extended minus gene-boundary contrasts')]:
 rows=read('verification_bootstrap/'+file)
 s.append(section(title,['Comparison','Dataset','Model','Metric','Paired difference','95% CI lower','95% CI upper'],list(rows[0]),rows,['text']*4+['float']*3))
notes=[
 ['Scope','Separate sensitivity analysis using the original 2,503-person cohort, fixed 2,002-person training allocation, 501-person test allocation and five original fitting folds. This is distinct from the matched-panel controlled allocations.'],
 ['Candidate inventories','Start from pre-MAF/pre-variant-missingness candidates in fixed gene-boundary and gene-plus-1-Mb intervals. Combined candidates: 4,815 within genes and 99,141 in extended regions. Upstream variant-type selection and the fixed cohort were retained.'],
 ['Partition-specific filtering','MAF >=1% among called diploid genotypes and variant missingness <=5% were recalculated within each fitting partition. Evaluation participants did not determine eligibility. Counts describe eligibility before fitting-only constant-feature removal.'],
 ['Preprocessing','Mean imputation, constant-feature removal and logistic-regression scaling were fitted within each fitting partition and applied to its evaluation participants. Retained predictors in performance tables are after constant-feature removal.'],
 ['Model parameters','Original parameters were frozen without retuning: logistic C=0.1; XGBoost depth 3, 250 trees and learning rate 0.05. This is not a fully nested discovery and tuning pipeline.'],
 ['Evaluation status','The original test results had already been inspected. Reuse is sensitivity analysis, not a newly untouched evaluation or independent validation.'],
 ['Score units and directions','Accuracies, macro F1 scores and differences are proportions. Multiply accuracy differences by 100 for percentage points. Filtering change = training-only minus cohort-wide filtering. Interval contrast = extended minus gene boundaries.'],
 ['Paired uncertainty','10,000 super-population-stratified family-group bootstrap resamples, seed 20261011, shared across original and new predictions. Conditional 95% percentile intervals use linear quantiles. Models were not refitted during bootstrap.'],
 ['Cross-validation','Five overlapping fitting folds. Means are descriptive and do not provide independent validation. Fold-level evaluation samples differ from the fixed held-out set.'],
 ['Limits','This sensitivity analysis did not rerun marker-count-matched, LD-pruned or SHAP-ranking comparisons. Those are reported separately in the other controlled-analysis worksheets.'],
 ['Dataset codes','combined = BRCA1 and BRCA2 together; gene = gene boundaries; flank1Mb = complete gene plus 1 Mb on each side, not flank-only variants.'],
]
s.append(dict(title='Definitions and methods',headers=['Item','Description'],rows=notes,kinds=['text','text'],widths=[34,100],layout='wide_description'))
sources=[BASE/'metrics.tsv',BASE/'partition_feature_counts.tsv',BASE/'policy.json',BASE/'ASCERTAINMENT_COMPLETE.json',verified/'paired_filtering_changes.tsv',verified/'paired_interval_contrasts.tsv',verified/'CV_descriptive_summary.tsv',verified/'policy.json',verified/'COMPLETE.json']
s.append(dict(title='Source records',headers=['Source identifier','SHA256'],rows=[[str(p.relative_to(BASE)).replace('\\','/'),sha(p)] for p in sources],kinds=['text','text'],widths=[48,72]))
payload=dict(source_sha256=sha(SRC),sheets=[dict(name='Training-only filtering',note='Sensitivity analysis reusing the previously inspected test set. Scores and paired differences are proportions. Original and matched-panel worksheets retain their existing results.',sections=s)])
(OUT/'payload.json').write_text(json.dumps(payload,indent=2)+'\n')
builder=(ROOT/'work/s6_update/build_s6.mjs').read_text()
builder=builder.replace('S6_Update_2026_12_05','S6_Filtering_Update_2026_12_05').replace('ControlsTable','TrainingFilterTable')
builder=builder.replace("const image=await book.render({sheetName:'Definitions and methods',range:'A19:B25',scale:1,format:'png'});","const image=await book.render({sheetName:'Training-only filtering',range:'A120:M132',scale:1,format:'png'});")
(OUT/'build.mjs').write_text(builder)
package=(ROOT/'work/s6_update/package_s6.py').read_text()
package=package.replace("HERE=Path(__file__).resolve().parents[2]/'outputs/S6_Update_2026_12_05'","HERE=Path(__file__).resolve().parent")
start=package.index('    # Update the scope description')
end=package.index("    if 'docProps/app.xml'",start)
package=package[:start]+package[end:]
(OUT/'package.py').write_text(package)
print('Source hashes verified. Prepared',sum(len(x['rows']) for x in s),'rows in',len(s),'sections. Existing S6 backed up.')
