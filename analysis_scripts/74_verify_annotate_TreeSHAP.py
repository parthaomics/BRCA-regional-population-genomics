import argparse,csv,hashlib,json,math
from pathlib import Path
import numpy as np

def read(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()
def write(path,data):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),delimiter='\t');w.writeheader();w.writerows(data)
def close(a,b):assert math.isclose(float(a),float(b),rel_tol=1e-10,abs_tol=1e-12),(a,b)

ap=argparse.ArgumentParser();ap.add_argument('--project',default='/mnt/c/BRCA_October26');ap.add_argument('--out',default=None)
args=ap.parse_args();p=Path(args.project);source=p/'analysis/ML/TreeSHAP'
out=Path(args.out) if args.out else source/'annotated';out.mkdir(parents=True,exist_ok=True)
complete=json.loads((source/'TREESHAP_COMPLETE.json').read_text())
assert complete['models']==6 and complete['participants_per_model']==501
for filename,digest in complete['output_sha256'].items():assert sha(source/filename)==digest,f'Changed TreeSHAP file: {filename}'
classes=['AFR','AMR','EAS','EUR','SAS']
annotation_path=p/'analysis/annotation/integrated/Integrated_variant_inventory.tsv'
inventory=read(annotation_path);annotations={r['variant_ID']:r for r in inventory}
assert len(inventory)==len(annotations)==20943
for r in inventory:assert r['variant_ID']==f"{r['chromosome']}:{r['position']}:{r['REF']}:{r['ALT']}"
summary=read(source/'TreeSHAP_summary.tsv');assert len(summary)==6
rankings={};top=[];checked=[]
for report in summary:
    dataset=report['dataset'];ranked=read(source/'rankings'/f'{dataset}_TreeSHAP.tsv')
    features=read(p/f'analysis/ML/heldout/features/{dataset}_xgboost.tsv')
    assert len(ranked)==len(features)==int(report['candidate_features'])
    retained=[r['variant_ID'] for r in features if r['retained_for_fitted_model']=='1']
    abs_sum=np.zeros((5,len(retained)),dtype=np.float64);signed_sum=np.zeros_like(abs_sum)
    predictions={r['IID']:r for r in read(p/f'analysis/ML/heldout/predictions/{dataset}_xgboost.tsv')}
    seen=set();error=0.;batches=sorted((source/'contributions'/dataset).glob('batch_*.npz'))
    assert len(batches)==16
    for path in batches:
        with np.load(path,allow_pickle=False) as archive:
            ids=archive['IID'].tolist();assert not seen.intersection(ids);seen.update(ids)
            assert archive['classes'].tolist()==classes and archive['retained_variant_ID'].tolist()==retained
            phi=archive['SHAP'].astype(np.float64);bias=archive['bias'];margin=archive['raw_margin']
            assert phi.shape==(len(ids),5,len(retained)) and np.isfinite(phi).all()
            reconstructed=phi.sum(axis=2)+bias
            assert np.allclose(reconstructed,margin,rtol=2e-5,atol=2e-4)
            error=max(error,float(np.abs(reconstructed-margin).max()))
            exponent=np.exp(reconstructed-reconstructed.max(axis=1,keepdims=True));prob=exponent/exponent.sum(axis=1,keepdims=True)
            expected=np.array([[float(predictions[i]['probability_'+c]) for c in classes] for i in ids])
            assert np.allclose(prob,expected,rtol=2e-5,atol=2e-5)
            abs_sum+=np.abs(phi).sum(axis=0);signed_sum+=phi.sum(axis=0)
    assert seen==set(predictions) and len(seen)==501
    mean_abs=abs_sum/501;mean_signed=signed_sum/501
    feature_index={r['variant_ID']:j for j,r in enumerate(features)}
    retained_index={v:j for j,v in enumerate(retained)}
    assert len({r['variant_ID'] for r in ranked})==len(ranked)
    assert {r['variant_ID'] for r in ranked}==set(feature_index)
    for r in ranked:
        vid=r['variant_ID'];assert vid in annotations
        a=annotations[vid]
        for key in ['chromosome','position','REF','ALT','gene_region','within_gene_boundaries']:assert r[key]==a[key],(dataset,vid,key)
        j=retained_index.get(vid)
        values=np.zeros(5) if j is None else mean_abs[:,j]
        signs=np.zeros(5) if j is None else mean_signed[:,j]
        close(r['global_mean_absolute_SHAP'],values.mean())
        for k,c in enumerate(classes):
            close(r['mean_absolute_SHAP_'+c],values[k]);close(r['mean_signed_SHAP_'+c],signs[k])
    ordered=sorted(ranked,key=lambda r:(-float(r['global_mean_absolute_SHAP']),r['variant_ID']))
    assert ranked==ordered and [int(r['rank']) for r in ranked]==list(range(1,len(ranked)+1))
    rankings[dataset]={r['variant_ID']:r for r in ranked}
    selected=[r for r in ranked if float(r['global_mean_absolute_SHAP'])>0][:50]
    for r in selected:
        joined=dict(r)
        for key,value in annotations[r['variant_ID']].items():
            if key not in joined:joined[key]=value
        top.append(joined)
    checked.append(dict(dataset=dataset,verified_variants=len(ranked),verified_individuals=501,
        reconstructed_class_predictions=2505,top_variants_exported=len(selected),maximum_additivity_error=error,
        leading_variant=ranked[0]['variant_ID'],leading_global_mean_absolute_SHAP=float(ranked[0]['global_mean_absolute_SHAP'])))
    print(f'PASS: {dataset}: all {len(ranked):,} ranks and exact annotation joins verified',flush=True)
master=[]
for a in inventory:
    row=dict(a)
    for dataset,mapping in rankings.items():
        r=mapping.get(a['variant_ID'])
        row[dataset+'_rank']=int(r['rank']) if r else ''
        row[dataset+'_mean_absolute_SHAP']=float(r['global_mean_absolute_SHAP']) if r else ''
    master.append(row)
write(out/'annotated_variant_inventory.tsv',master)
write(out/'top50_annotated_per_model.tsv',top);write(out/'TreeSHAP_verification_summary.tsv',checked)
integer={'rank','position','within_gene_boundaries','retained_for_fitted_model','used_in_tree_split',
    'VEP_has_canonical_transcript','ClinVar_matched_records','ClinVar_records_without_CLNSIG','cCRE_primary_overlap',
    'cCRE_insertion_boundary_contacts','GTEx_association_records','GTEx_BRCA1_expression_match','GTEx_BRCA2_expression_match','gnomAD_AN'}
def spec(name,data):
    headers=list(data[0]);result=[]
    for row in data:
        converted=[]
        for key in headers:
            v=row[key]
            if v=='':v=None
            elif key in integer or key.endswith('_rank'):v=int(v)
            elif 'SHAP' in key or key.startswith('gnomAD_AF'):v=float(v)
            converted.append(v)
        result.append(converted)
    return dict(name=name,headers=headers,rows=result)
payload=[spec('Top 50 per model',top),spec('Complete inventory',master),spec('Verification summary',checked)]
(out/'workbook_data.json').write_text(json.dumps(payload,indent=2)+'\n')
policy=dict(annotation_inventory_sha256=sha(annotation_path),TreeSHAP_manifest_sha256=sha(source/'TREESHAP_COMPLETE.json'),
    script_sha256=sha(Path(__file__)),variants=20943,models=6,top_rows=len(top),
    joining='Exact variant ID and independent CHROM/POS/REF/ALT identity checks',
    missing_model_rank='Blank when variant lies outside model scope; zero SHAP remains numerical zero when within scope.',
    shortlist='Top 50 nonzero contributions per model; descriptive presentation list, not final prioritisation or a significance threshold.',
    interpretation='Model-specific population classification contributions, not independent causal effects or clinical pathogenicity. Training-fold stability remains pending.')
(out/'annotation_join_policy.json').write_text(json.dumps(policy,indent=2)+'\n')
print('\nANNOTATED TREESHAP CHECKS PASSED: full contributions reconciled; all 20943 annotation identities retained.')
print('No model refitted and no evidence score assigned. Training-fold ranking stability remains pending.')
print(f'Output: {out}')
