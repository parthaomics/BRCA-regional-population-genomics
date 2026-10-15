"""Descriptive TreeSHAP stability using fixed family-aware training folds."""
import os
for n in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[n]='4'
import argparse,csv,hashlib,json,itertools,time
from pathlib import Path
from importlib.metadata import version
import numpy as np
import joblib
import xgboost as xgb
from sklearn.pipeline import make_pipeline
from sklearn.feature_selection import VarianceThreshold
from sklearn.metrics import accuracy_score,balanced_accuracy_score,f1_score
from threadpoolctl import threadpool_limits

def read(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()
def write(path,data):
    tmp=path.with_suffix('.tmp')
    with tmp.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),delimiter='\t');w.writeheader();w.writerows(data)
    tmp.replace(path)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--project',default='/mnt/c/BRCA_October26')
    p=Path(ap.parse_args().project);cv=p/'analysis/ML/training_CV'
    lock_path=cv/'verified/frozen_model_selections.json';lock=json.loads(lock_path.read_text())
    assert sha(cv/'CV_policy.json')==lock['CV_policy_sha256']
    assert sha(cv/'CV_selected_configurations.tsv')==lock['selection_table_sha256']
    policy=json.loads((cv/'CV_policy.json').read_text())
    for path,digest in policy['sources'].items():assert sha(Path(path))==digest,f'Input changed: {path}'
    for package,value in policy['packages'].items():assert version(package)==value,f'Package changed: {package}'
    settings=[r for r in lock['selected_configurations'] if r['model']=='xgboost'];assert len(settings)==6
    assignments=read(p/'metadata/ML/splits/sample_split_assignments.tsv');lookup={r['IID']:r for r in assignments}
    train=[r for r in assignments if r['PARTITION']=='train'];test=[r for r in assignments if r['PARTITION']=='test']
    assert len(train)==2002 and len(test)==501 and len(lookup)==2503
    assert {r['FAMILY_GROUP'] for r in train}.isdisjoint({r['FAMILY_GROUP'] for r in test})
    classes=['AFR','AMR','EAS','EUR','SAS']
    expected={(r['dataset'],r['configuration'],int(r['fold'])):r for r in read(cv/'CV_fold_scores.tsv')}
    out=p/'analysis/ML/SHAP_stability';out.mkdir(parents=True,exist_ok=True)
    for directory in ['fold_results','models']:(out/directory).mkdir(exist_ok=True)
    provenance={'frozen_settings_sha256':sha(lock_path),'CV_policy_sha256':sha(cv/'CV_policy.json'),
        'script_sha256':sha(Path(__file__)),'packages':policy['packages'],'seed':20261009,
        'method':'Refit frozen XGBoost settings in each training fitting fold; native exact TreeSHAP on that fold validation participants only.',
        'heldout_policy':'Skip held-out genotype rows before dosage decoding; no held-out SHAP or performance enters these summaries.',
        'top_rule':'First 50 nonzero global mean absolute contributions, ties ordered by variant ID.',
        'interpretation':'Descriptive stability after training-CV parameter selection, not nested independent validation. Fitting folds overlap; correlated variants can exchange attribution.',
        'preprocessing':'Remove training-constant features within each fitting fold; no missing calls permitted.'}
    file=out/'stability_policy.json';text=json.dumps(provenance,sort_keys=True,indent=2)+'\n'
    if file.exists():assert file.read_text()==text,'Existing stability provenance differs; do not reuse checkpoints'
    file.write_text(text)
    all_aggregate=[];all_overlaps=[];reports=[];fold_reports=[]
    for scope,nvariants in [('gene',877),('flank1Mb',20943)]:
        base=p/f'analysis/ML/genotypes/combined_{scope}_ALT'
        features=read(Path(str(base)+'.features.tsv'));assert len(features)==nvariants
        ids=[];matrix=[];seen=set()
        with Path(str(base)+'.raw').open() as f:
            assert next(f).split()[6:]==[r['raw_column'] for r in features]
            for line in f:
                fid,iid=line.split(None,2)[:2]
                assert iid in lookup and iid not in seen and fid==lookup[iid]['FID'];seen.add(iid)
                if lookup[iid]['PARTITION']=='test':continue
                x=np.asarray(line.split()[6:],dtype=np.float32)
                assert len(x)==nvariants and np.isfinite(x).all() and np.isin(x,[0,1,2]).all()
                ids.append(iid);matrix.append(x)
        assert seen==set(lookup) and len(ids)==2002
        X=np.stack(matrix);del matrix
        y=np.array([classes.index(lookup[i]['SUPERPOP']) for i in ids])
        folds=np.array([int(lookup[i]['TRAINING_VALIDATION_FOLD']) for i in ids])
        groups=np.array([lookup[i]['FAMILY_GROUP'] for i in ids])
        for setting in [r for r in settings if r['dataset'].endswith('_'+scope)]:
            dataset=setting['dataset'];locus=dataset.rsplit('_',1)[0]
            columns=np.array([j for j,r in enumerate(features) if locus=='combined' or r['gene_region']==locus])
            selected_features=[features[j] for j in columns];data=X[:,columns]
            fold_scores=[];fold_ranks=[];top_sets=[]
            for fold in range(1,6):
                fit=folds!=fold;valid=folds==fold
                assert set(groups[fit]).isdisjoint(set(groups[valid]))
                assert set(y[fit])==set(y[valid])==set(range(5))
                prefix=out/'fold_results'/f'{dataset}_fold{fold}'
                done=Path(str(prefix)+'.complete.json')
                result_path=Path(str(prefix)+'.npz');metrics_path=Path(str(prefix)+'.metrics.json')
                if done.exists():
                    saved=json.loads(done.read_text())
                    for name,digest in saved['files'].items():assert sha(out/name)==digest
                    with np.load(result_path,allow_pickle=False) as a:
                        assert a['variant_ID'].tolist()==[r['variant_ID'] for r in selected_features]
                        scores=a['global_mean_absolute_SHAP'].copy()
                    report=json.loads(metrics_path.read_text())
                    print(f'RESUME: {dataset} fold {fold}',flush=True)
                else:
                    print(f'FITTING AND EXPLAINING: {dataset} fold {fold}/5; validation={int(valid.sum())}',flush=True)
                    start=time.monotonic()
                    model=make_pipeline(VarianceThreshold(),xgb.XGBClassifier(**setting['parameters'],
                        learning_rate=0.05,subsample=1.0,colsample_bytree=1.0,reg_lambda=1.0,
                        objective='multi:softprob',num_class=5,eval_metric='mlogloss',
                        tree_method='hist',device='cpu',n_jobs=4,random_state=20261009))
                    with threadpool_limits(limits=4):
                        model.fit(data[fit],y[fit]);prob=model.predict_proba(data[valid])
                    pred=prob.argmax(axis=1)
                    actual={'accuracy':float(accuracy_score(y[valid],pred)),
                        'balanced_accuracy':float(balanced_accuracy_score(y[valid],pred)),
                        'macro_F1':float(f1_score(y[valid],pred,average='macro',zero_division=0)),
                        'weighted_F1':float(f1_score(y[valid],pred,average='weighted',zero_division=0))}
                    original=expected[(dataset,setting['configuration'],fold)]
                    for metric,value in actual.items():assert np.isclose(value,float(original[metric]),rtol=1e-10,atol=1e-10),'Refitted CV metrics differ'
                    support=model[0].get_support();assert int(support.sum())==int(original['retained_features'])
                    retained=np.flatnonzero(support);booster=model[-1].get_booster()
                    validation=model[0].transform(data[valid]);n=int(valid.sum())
                    abs_sum=np.zeros((5,len(retained)),dtype=np.float64);signed_sum=np.zeros_like(abs_sum)
                    error=0.
                    for start_batch in range(0,n,32):
                        end=min(start_batch+32,n);dm=xgb.DMatrix(validation[start_batch:end],nthread=4)
                        phi=booster.predict(dm,pred_contribs=True,approx_contribs=False,strict_shape=True)
                        margin=booster.predict(dm,output_margin=True,strict_shape=True)
                        assert phi.shape==(end-start_batch,5,len(retained)+1) and np.isfinite(phi).all()
                        reconstructed=phi.astype(np.float64).sum(axis=2)
                        error=max(error,float(np.abs(reconstructed-margin).max()))
                        assert np.allclose(reconstructed,margin,rtol=2e-5,atol=2e-4)
                        exp=np.exp(reconstructed-reconstructed.max(axis=1,keepdims=True));recovered=exp/exp.sum(axis=1,keepdims=True)
                        assert np.allclose(recovered,prob[start_batch:end],rtol=2e-5,atol=2e-5)
                        v=phi[:,:,:-1].astype(np.float64);abs_sum+=np.abs(v).sum(axis=0);signed_sum+=v.sum(axis=0)
                    scores=np.zeros(len(columns));scores[retained]=abs_sum.sum(axis=0)/(n*5)
                    np.savez_compressed(result_path,variant_ID=np.asarray([r['variant_ID'] for r in selected_features]),
                        retained_feature_indices=retained,mean_absolute_SHAP_per_class=abs_sum/n,
                        mean_signed_SHAP_per_class=signed_sum/n,global_mean_absolute_SHAP=scores,
                        validation_IID=np.asarray([i for i,m in zip(ids,valid) if m]),classes=np.asarray(classes))
                    model_path=out/'models'/f'{dataset}_fold{fold}.joblib';joblib.dump(model,model_path,compress=3)
                    report=dict(dataset=dataset,fold=fold,configuration=setting['configuration'],
                        fitting_samples=int(fit.sum()),validation_samples=n,candidate_features=len(columns),
                        retained_features=len(retained),maximum_additivity_error=error,
                        elapsed_seconds=round(time.monotonic()-start,2),**actual)
                    metrics_path.write_text(json.dumps(report,indent=2)+'\n')
                    saved={'files':{str(f.relative_to(out)):sha(f) for f in [result_path,metrics_path,model_path]}}
                    done.write_text(json.dumps(saved,indent=2)+'\n')
                    del model,validation,phi,dm,booster
                    print(f'PASS: {dataset} fold {fold}; CV metrics reproduced; SHAP reconstructed',flush=True)
                assert scores.shape==(len(columns),) and np.isfinite(scores).all() and (scores>=0).all()
                order=sorted((j for j in range(len(columns)) if scores[j]>0),key=lambda j:(-scores[j],selected_features[j]['variant_ID']))
                ranks={j:rank for rank,j in enumerate(order,1)}
                top_sets.append(set(order[:50]));fold_scores.append(scores);fold_ranks.append(ranks);fold_reports.append(report)
            values=np.stack(fold_scores);model_rows=[]
            for j,f in enumerate(selected_features):
                r=dict(dataset=dataset,variant_ID=f['variant_ID'],chromosome=f['chromosome'],position=int(f['position']),
                    REF=f['REF'],ALT=f['ALT'],gene_region=f['gene_region'],within_gene_boundaries=int(f['within_gene_boundaries']),
                    folds_in_top50=sum(j in t for t in top_sets),folds_with_nonzero_SHAP=int((values[:,j]>0).sum()),
                    mean_fold_mean_absolute_SHAP=float(values[:,j].mean()),SD_fold_mean_absolute_SHAP=float(values[:,j].std(ddof=1)))
                for k in range(5):
                    r[f'fold{k+1}_positive_SHAP_rank']=fold_ranks[k].get(j,'')
                    r[f'fold{k+1}_mean_absolute_SHAP']=float(values[k,j])
                model_rows.append(r)
            model_rows.sort(key=lambda r:(-r['folds_in_top50'],-r['mean_fold_mean_absolute_SHAP'],r['variant_ID']))
            all_aggregate.extend(model_rows)
            overlaps=[]
            for a,b in itertools.combinations(range(5),2):
                intersection=len(top_sets[a]&top_sets[b]);union=len(top_sets[a]|top_sets[b])
                value=intersection/union if union else 1.
                row=dict(dataset=dataset,fold_A=a+1,fold_B=b+1,top50_A=len(top_sets[a]),top50_B=len(top_sets[b]),
                    intersection=intersection,union=union,Jaccard=value)
                all_overlaps.append(row);overlaps.append(value)
            reports.append(dict(dataset=dataset,folds=5,candidate_features=len(columns),
                variants_in_top50_any_fold=sum(r['folds_in_top50']>0 for r in model_rows),
                variants_in_top50_all_five_folds=sum(r['folds_in_top50']==5 for r in model_rows),
                mean_pairwise_top50_Jaccard=float(np.mean(overlaps)),
                minimum_pairwise_top50_Jaccard=float(min(overlaps)),maximum_pairwise_top50_Jaccard=float(max(overlaps))))
            write(out/'variant_ranking_stability.tsv',all_aggregate);write(out/'fold_top50_overlap.tsv',all_overlaps)
            write(out/'stability_model_summary.tsv',reports);write(out/'refitted_fold_metrics.tsv',fold_reports)
            del data
        del X
    assert len(fold_reports)==30 and len(reports)==6 and len(all_overlaps)==60 and len(all_aggregate)==43640
    outputs={name:sha(out/name) for name in ['variant_ranking_stability.tsv','fold_top50_overlap.tsv','stability_model_summary.tsv','refitted_fold_metrics.tsv']}
    (out/'STABILITY_COMPLETE.json').write_text(json.dumps(dict(models=6,fits=30,training_participants=2002,
        heldout_genotypes_decoded=0,policy_sha256=sha(file),output_sha256=outputs),indent=2)+'\n')
    print('\nTRAINING-FOLD STABILITY CHECKS PASSED: 30 refits; six models; 60 fold-pair comparisons.')
    print('Original CV metrics reproduced. Held-out genotype values were not decoded.')
    print('Frozen final models and held-out evaluation unchanged. Stability is descriptive, not a causal or significance test.')
    print(f'Output: {out}')

if __name__=='__main__':main()
