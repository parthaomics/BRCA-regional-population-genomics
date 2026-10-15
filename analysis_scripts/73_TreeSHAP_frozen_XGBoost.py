"""Native exact TreeSHAP for six frozen XGBoost models; no model fitting."""
import os
for n in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[n]='4'
import argparse,csv,hashlib,json
from pathlib import Path
from importlib.metadata import version
import numpy as np
import joblib
import xgboost as xgb

def read(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()
def write(p,rows):
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)

ap=argparse.ArgumentParser();ap.add_argument('--project',default='/mnt/c/BRCA_October26')
p=Path(ap.parse_args().project);held=p/'analysis/ML/heldout'
complete=json.loads((held/'EVALUATION_COMPLETE.json').read_text())
assert sha(held/'evaluation_policy.json')==complete['policy_sha256']
for filename,digest in complete['output_sha256'].items():assert sha(held/filename)==digest,f'Changed evaluation: {filename}'
evaluation=json.loads((held/'evaluation_policy.json').read_text())
assert version('xgboost')==evaluation['packages']['xgboost'],'Use the original ML environment'
out=p/'analysis/ML/TreeSHAP';out.mkdir(parents=True,exist_ok=True)
if (out/'TREESHAP_COMPLETE.json').exists():raise RuntimeError('TreeSHAP already completed. Preserve existing results.')
for name in ['rankings','contributions']:(out/name).mkdir(exist_ok=True)
split_path=p/'metadata/ML/splits/sample_split_assignments.tsv'
assignments=read(split_path);lookup={r['IID']:r for r in assignments}
test={r['IID'] for r in assignments if r['PARTITION']=='test'};assert len(test)==501
classes=['AFR','AMR','EAS','EUR','SAS']
summary=[];tops=[];fingerprints={}
for scope,nfeatures in [('gene',877),('flank1Mb',20943)]:
    base=p/f'analysis/ML/genotypes/combined_{scope}_ALT'
    original=read(Path(str(base)+'.features.tsv'));assert len(original)==nfeatures
    ids=[];matrix=[]
    with Path(str(base)+'.raw').open() as f:
        assert next(f).split()[6:]==[r['raw_column'] for r in original]
        for line in f:
            identity=line.split(None,2);iid=identity[1]
            if iid not in test:continue
            x=np.asarray(line.split()[6:],dtype=np.float32)
            assert len(x)==nfeatures and np.isfinite(x).all() and np.isin(x,[0,1,2]).all()
            ids.append(iid);matrix.append(x)
    assert len(ids)==len(set(ids))==501 and set(ids)==test
    X=np.stack(matrix);del matrix
    for locus in ['combined','BRCA1','BRCA2']:
        dataset=f'{locus}_{scope}';name=dataset+'_xgboost'
        print(f'EXPLAINING: {dataset}; all 501 held-out participants; five classes',flush=True)
        features=read(held/'features'/f'{name}.tsv')
        columns=np.array([j for j,r in enumerate(original) if locus=='combined' or r['gene_region']==locus])
        assert [r['variant_ID'] for r in features]==[original[j]['variant_ID'] for j in columns]
        model=joblib.load(held/'models'/f'{name}.joblib')
        assert len(model)==2 and np.array_equal(model[-1].classes_,np.arange(5))
        support=model[0].get_support()
        assert np.array_equal(support,np.array([int(r['retained_for_fitted_model']) for r in features],dtype=bool))
        retained=np.flatnonzero(support);booster=model[-1].get_booster()
        assert booster.num_features()==len(retained)
        saved={r['IID']:r for r in read(held/'predictions'/f'{name}.tsv')};assert set(saved)==test
        abs_sum=np.zeros((5,len(retained)),dtype=np.float64)
        signed_sum=np.zeros_like(abs_sum);max_error=0.;checked=0
        model_out=out/'contributions'/dataset;model_out.mkdir(exist_ok=True)
        for start in range(0,501,32):
            end=min(start+32,501);batch_ids=ids[start:end]
            transformed=model[0].transform(X[start:end,columns])
            dm=xgb.DMatrix(transformed,nthread=4)
            phi=booster.predict(dm,pred_contribs=True,approx_contribs=False,strict_shape=True)
            margin=booster.predict(dm,output_margin=True,strict_shape=True)
            assert phi.shape==(end-start,5,len(retained)+1) and margin.shape==(end-start,5)
            assert np.isfinite(phi).all()
            reconstructed=phi.astype(np.float64).sum(axis=2)
            error=float(np.max(np.abs(reconstructed-margin)));max_error=max(max_error,error)
            assert np.allclose(reconstructed,margin,rtol=2e-5,atol=2e-4),'SHAP additivity failed'
            shifted=reconstructed-reconstructed.max(axis=1,keepdims=True)
            exp=np.exp(shifted);prob=exp/exp.sum(axis=1,keepdims=True)
            expected=np.array([[float(saved[i]['probability_'+c]) for c in classes] for i in batch_ids])
            assert np.allclose(prob,expected,rtol=2e-5,atol=2e-5),'SHAP reconstruction differs from saved test probabilities'
            values=phi[:,:,:-1].astype(np.float64)
            abs_sum+=np.abs(values).sum(axis=0);signed_sum+=values.sum(axis=0)
            checked+=len(batch_ids)*5
            file=model_out/f'batch_{start:04d}_{end-1:04d}.npz'
            np.savez_compressed(file,IID=np.asarray(batch_ids),classes=np.asarray(classes),
                retained_variant_ID=np.asarray([features[j]['variant_ID'] for j in retained]),
                SHAP=phi[:,:,:-1],bias=phi[:,:,-1],raw_margin=margin)
            fingerprints[str(file.relative_to(out))]=sha(file)
        assert checked==2505
        mean_abs=np.zeros((5,len(features)));mean_signed=np.zeros_like(mean_abs)
        mean_abs[:,retained]=abs_sum/501;mean_signed[:,retained]=signed_sum/501
        global_mean=mean_abs.mean(axis=0)
        assert np.allclose(global_mean[retained],abs_sum.sum(axis=0)/(501*5),rtol=1e-12,atol=1e-12)
        tree_features=booster.get_score(importance_type='weight')
        used=set()
        for f in tree_features:
            assert f.startswith('f') and f[1:].isdigit()
            j=int(f[1:]);assert 0<=j<len(retained);used.add(int(retained[j]))
        ordering=sorted(range(len(features)),key=lambda j:(-global_mean[j],features[j]['variant_ID']))
        ranked=[]
        for rank,j in enumerate(ordering,1):
            r=dict(dataset=dataset,rank=rank,variant_ID=features[j]['variant_ID'],
                chromosome=features[j]['chromosome'],position=int(features[j]['position']),
                REF=features[j]['REF'],ALT=features[j]['ALT'],gene_region=features[j]['gene_region'],
                within_gene_boundaries=int(features[j]['within_gene_boundaries']),
                retained_for_fitted_model=int(support[j]),used_in_tree_split=int(j in used),
                global_mean_absolute_SHAP=float(global_mean[j]))
            for k,c in enumerate(classes):
                r['mean_absolute_SHAP_'+c]=float(mean_abs[k,j])
                r['mean_signed_SHAP_'+c]=float(mean_signed[k,j])
            ranked.append(r)
        file=out/'rankings'/f'{dataset}_TreeSHAP.tsv';write(file,ranked);fingerprints[str(file.relative_to(out))]=sha(file)
        tops.extend([r for r in ranked if r['global_mean_absolute_SHAP']>0][:50])
        summary.append(dict(dataset=dataset,heldout_participants=501,classes=5,candidate_features=len(features),
            retained_features=len(retained),features_used_in_tree_splits=len(used),
            features_with_nonzero_SHAP=int((global_mean>0).sum()),
            checked_class_predictions=checked,maximum_additivity_error=max_error,
            leading_variant=ranked[0]['variant_ID'],leading_mean_absolute_SHAP=ranked[0]['global_mean_absolute_SHAP']))
        print(f'PASS: {dataset}; 2505 class predictions reconstructed; additivity error={max_error:.3g}',flush=True)
        del model,transformed,phi,dm,booster
    del X
write(out/'TreeSHAP_summary.tsv',summary);write(out/'top50_per_model.tsv',tops)
policy=dict(method='XGBoost native exact TreeSHAP; pred_contribs=True; approx_contribs=False; tree-path-dependent training-cover reference',
    explained_participants=501,classes=classes,output_scale='raw class margin, not probability',
    ranking='mean absolute contribution across all held-out individuals and all five classes; bias excluded; ties ordered by variant ID',
    excluded_features='Training-constant features retained in inventory with zero contribution; flags identify exclusion.',
    interpretation='Post-evaluation model explanation, not independent validation or causal inference. Correlated variants can share or exchange attribution. Top-50 membership is descriptive, not a significance threshold.',
    comparison='XGBoost-specific explanation; does not explain logistic regression or establish XGBoost superiority.',
    source_evaluation_sha256=sha(held/'EVALUATION_COMPLETE.json'),split_sha256=sha(split_path),
    script_sha256=sha(Path(__file__)),xgboost_version=version('xgboost'))
(out/'TreeSHAP_policy.json').write_text(json.dumps(policy,indent=2)+'\n')
for name in ['TreeSHAP_summary.tsv','top50_per_model.tsv','TreeSHAP_policy.json']:fingerprints[name]=sha(out/name)
(out/'TREESHAP_COMPLETE.json').write_text(json.dumps(dict(models=6,participants_per_model=501,
    reconstructed_class_predictions=15030,output_sha256=fingerprints),indent=2)+'\n')
print('\nTREESHAP CHECKS PASSED: six models; 15030 reconstructed class predictions.')
print('All contributions and full variant rankings saved. No model refitted or retuned.')
print('Ranking stability, annotation integration and Excel tables remain pending.')
print(f'Output: {out}')
