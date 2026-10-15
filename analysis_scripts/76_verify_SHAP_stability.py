import argparse,csv,hashlib,json,itertools,math
from pathlib import Path
import numpy as np

def read(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()
def close(a,b):assert math.isclose(float(a),float(b),rel_tol=1e-10,abs_tol=1e-12),(a,b)
def write(path,data):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),delimiter='\t');w.writeheader();w.writerows(data)

ap=argparse.ArgumentParser();ap.add_argument('--project',default='/mnt/c/BRCA_October26');ap.add_argument('--out',default=None)
args=ap.parse_args();p=Path(args.project);base=p/'analysis/ML/SHAP_stability'
out=Path(args.out) if args.out else base/'verified';out.mkdir(parents=True,exist_ok=True)
complete=json.loads((base/'STABILITY_COMPLETE.json').read_text())
assert complete['fits']==30 and complete['heldout_genotypes_decoded']==0
assert sha(base/'stability_policy.json')==complete['policy_sha256']
policy=json.loads((base/'stability_policy.json').read_text())
cv=p/'analysis/ML/training_CV'
assert sha(cv/'CV_policy.json')==policy['CV_policy_sha256']
assert sha(cv/'verified/frozen_model_selections.json')==policy['frozen_settings_sha256']
for filename,digest in json.loads((cv/'CV_policy.json').read_text())['sources'].items():
    local=Path('C:/'+filename[len('/mnt/c/'):]) if filename.startswith('/mnt/c/') and p.drive else Path(filename)
    assert sha(local)==digest,f'Changed CV input: {filename}'
for filename,digest in complete['output_sha256'].items():assert sha(base/filename)==digest
assignments=read(p/'metadata/ML/splits/sample_split_assignments.tsv')
train={r['IID']:r for r in assignments if r['PARTITION']=='train'}
assert len(train)==2002
original_cv={(r['dataset'],r['configuration'],int(r['fold'])):r for r in read(p/'analysis/ML/training_CV/CV_fold_scores.tsv')}
aggregate=read(base/'variant_ranking_stability.tsv');summaries=read(base/'stability_model_summary.tsv')
overlaps=read(base/'fold_top50_overlap.tsv');reported_folds=read(base/'refitted_fold_metrics.tsv')
assert len(aggregate)==43640 and len(summaries)==6 and len(overlaps)==60 and len(reported_folds)==30
annotation_path=p/'analysis/annotation/integrated/Integrated_variant_inventory.tsv'
annotations={r['variant_ID']:r for r in read(annotation_path)};assert len(annotations)==20943
annotated=[]
for report in summaries:
    dataset=report['dataset'];group=[r for r in aggregate if r['dataset']==dataset]
    assert len(group)==int(report['candidate_features']) and len({r['variant_ID'] for r in group})==len(group)
    ids=None;fold_values=[];ranks=[];tops=[]
    for fold in range(1,6):
        prefix=base/'fold_results'/f'{dataset}_fold{fold}'
        checkpoint=json.loads(Path(str(prefix)+'.complete.json').read_text())
        for filename,digest in checkpoint['files'].items():assert sha(base/filename)==digest
        metrics=json.loads(Path(str(prefix)+'.metrics.json').read_text())
        table=[r for r in reported_folds if r['dataset']==dataset and int(r['fold'])==fold];assert len(table)==1
        for key,v in table[0].items():
            if isinstance(metrics[key],(int,float)):close(v,metrics[key])
            else:assert v==metrics[key]
        cv=original_cv[(dataset,metrics['configuration'],fold)]
        for key in ['accuracy','balanced_accuracy','macro_F1','weighted_F1','retained_features']:close(metrics[key],cv[key])
        with np.load(Path(str(prefix)+'.npz'),allow_pickle=False) as a:
            assert a['classes'].tolist()==['AFR','AMR','EAS','EUR','SAS']
            current=a['variant_ID'].tolist()
            if ids is None:ids=current
            else:assert ids==current
            score=a['global_mean_absolute_SHAP'].copy()
            retained=a['retained_feature_indices'];means=a['mean_absolute_SHAP_per_class']
            assert means.shape==(5,len(retained))
            reconstructed=np.zeros(len(ids));reconstructed[retained]=means.mean(axis=0)
            assert np.allclose(score,reconstructed,rtol=1e-10,atol=1e-12)
            validation=a['validation_IID'].tolist()
            expected={i for i,r in train.items() if int(r['TRAINING_VALIDATION_FOLD'])==fold}
            assert len(validation)==len(set(validation)) and set(validation)==expected
            assert len(validation)==metrics['validation_samples']
        order=sorted((j for j in range(len(ids)) if score[j]>0),key=lambda j:(-score[j],ids[j]))
        ranks.append({ids[j]:rank for rank,j in enumerate(order,1)})
        tops.append({ids[j] for j in order[:50]});fold_values.append(score)
    values=np.stack(fold_values);index={vid:j for j,vid in enumerate(ids)}
    for r in group:
        vid=r['variant_ID'];j=index[vid];a=annotations[vid]
        for key in ['chromosome','position','REF','ALT','gene_region','within_gene_boundaries']:assert r[key]==a[key]
        assert int(r['folds_in_top50'])==sum(vid in t for t in tops)
        assert int(r['folds_with_nonzero_SHAP'])==int((values[:,j]>0).sum())
        close(r['mean_fold_mean_absolute_SHAP'],values[:,j].mean())
        close(r['SD_fold_mean_absolute_SHAP'],values[:,j].std(ddof=1))
        for k in range(5):
            assert r[f'fold{k+1}_positive_SHAP_rank']==str(ranks[k].get(vid,''))
            close(r[f'fold{k+1}_mean_absolute_SHAP'],values[k,j])
        if int(r['folds_in_top50'])>0:
            joined=dict(r)
            for key,v in a.items():
                if key not in joined:joined[key]=v
            annotated.append(joined)
    jaccards=[]
    for a,b in itertools.combinations(range(5),2):
        intersection=len(tops[a]&tops[b]);union=len(tops[a]|tops[b]);jaccard=intersection/union if union else 1.
        row=[r for r in overlaps if r['dataset']==dataset and int(r['fold_A'])==a+1 and int(r['fold_B'])==b+1];assert len(row)==1
        assert int(row[0]['intersection'])==intersection and int(row[0]['union'])==union
        assert int(row[0]['top50_A'])==len(tops[a]) and int(row[0]['top50_B'])==len(tops[b])
        close(row[0]['Jaccard'],jaccard);jaccards.append(jaccard)
    assert int(report['variants_in_top50_any_fold'])==len(set.union(*tops))
    assert int(report['variants_in_top50_all_five_folds'])==len(set.intersection(*tops))
    close(report['mean_pairwise_top50_Jaccard'],np.mean(jaccards))
    close(report['minimum_pairwise_top50_Jaccard'],min(jaccards));close(report['maximum_pairwise_top50_Jaccard'],max(jaccards))
    print(f"PASS: {dataset}; {report['variants_in_top50_all_five_folds']} variants in all five top-50 lists; mean Jaccard={float(report['mean_pairwise_top50_Jaccard']):.4f}")
write(out/'annotated_training_candidates.tsv',annotated)
compact=[{k:v for k,v in r.items() if not k.startswith('fold') or not k.endswith('_mean_absolute_SHAP')} for r in aggregate]
integer={'rank','position','within_gene_boundaries','folds','candidate_features','variants_in_top50_any_fold',
 'variants_in_top50_all_five_folds','fold_A','fold_B','top50_A','top50_B','intersection','union','folds_in_top50',
 'folds_with_nonzero_SHAP','VEP_has_canonical_transcript','ClinVar_matched_records','ClinVar_records_without_CLNSIG',
 'cCRE_primary_overlap','cCRE_insertion_boundary_contacts','GTEx_association_records','GTEx_BRCA1_expression_match',
 'GTEx_BRCA2_expression_match','gnomAD_AN'}
def spec(name,data):
    headers=list(data[0]);converted=[]
    for r in data:
        row=[]
        for key in headers:
            v=r[key]
            if v=='':v=None
            elif key in integer or key.endswith('_positive_SHAP_rank'):v=int(v)
            elif 'SHAP' in key or 'Jaccard' in key or key.startswith('gnomAD_AF'):v=float(v)
            row.append(v)
        converted.append(row)
    return dict(name=name,headers=headers,rows=converted)
payload=[spec('Model stability',summaries),spec('Annotated candidates',annotated),
         spec('All variant recurrence',compact),spec('Fold overlaps',overlaps)]
(out/'workbook_data.json').write_text(json.dumps(payload,indent=2)+'\n')
(out/'verification_policy.json').write_text(json.dumps(dict(source_stability_manifest_sha256=sha(base/'STABILITY_COMPLETE.json'),
    annotation_inventory_sha256=sha(annotation_path),script_sha256=sha(Path(__file__)),
    annotated_model_variant_rows=len(annotated),shortlist_rule='Appeared in at least one training-fold top-50 list; not a significance threshold or final prioritisation.'),indent=2)+'\n')
print('\nSTABILITY VERIFICATION CHECKS PASSED: 30 fold archives; 43640 recurrence rows; 60 overlaps reconciled.')
print('Annotations joined to training-derived candidates. No held-out ranking used for candidate inclusion.')
print(f'Output: {out}')
