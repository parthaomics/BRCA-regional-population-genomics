"""Evaluate every previously frozen configuration without retuning."""
import os
for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='4'
import argparse,csv,hashlib,json,time,warnings
from pathlib import Path
from importlib.metadata import version
import numpy as np
import joblib
from sklearn.pipeline import make_pipeline
from sklearn.feature_selection import VarianceThreshold
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.exceptions import ConvergenceWarning
from sklearn.metrics import accuracy_score,balanced_accuracy_score,f1_score,precision_recall_fscore_support,confusion_matrix
from xgboost import XGBClassifier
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
    p=Path(ap.parse_args().project)
    cv=p/'analysis/ML/training_CV';verified=cv/'verified'
    frozen_path=verified/'frozen_model_selections.json'
    lock=json.loads(frozen_path.read_text());policy=json.loads((cv/'CV_policy.json').read_text())
    assert sha(cv/'CV_policy.json')==lock['CV_policy_sha256']
    assert sha(cv/'CV_selected_configurations.tsv')==lock['selection_table_sha256']
    for file,digest in policy['sources'].items():assert sha(Path(file))==digest,f'Input changed: {file}'
    configurations=lock['selected_configurations'];assert len(configurations)==12
    expected={'combined_gene':877,'BRCA1_gene':579,'BRCA2_gene':298,
              'combined_flank1Mb':20943,'BRCA1_flank1Mb':9954,'BRCA2_flank1Mb':10989}
    assert {(r['dataset'],r['model']) for r in configurations}=={(d,m) for d in expected for m in ['logistic','xgboost']}
    out=p/'analysis/ML/heldout';out.mkdir(parents=True,exist_ok=True)
    if (out/'EVALUATION_COMPLETE.json').exists():
        raise RuntimeError('Completed evaluation already exists. Preserve it; do not overwrite or retune.')
    for d in ['models','predictions','features']:(out/d).mkdir(exist_ok=True)
    split_path=p/'metadata/ML/splits/sample_split_assignments.tsv'
    assignments=read(split_path);lookup={r['IID']:r for r in assignments}
    assert len(assignments)==len(lookup)==2503
    training=[r for r in assignments if r['PARTITION']=='train'];test=[r for r in assignments if r['PARTITION']=='test']
    assert len(training)==2002 and len(test)==501
    assert {r['FAMILY_GROUP'] for r in training}.isdisjoint({r['FAMILY_GROUP'] for r in test})
    classes=['AFR','AMR','EAS','EUR','SAS']
    provenance={'frozen_selection_sha256':sha(frozen_path),'split_sha256':sha(split_path),
        'packages':{n:version(n) for n in ['numpy','scikit-learn','xgboost','joblib']},
        'script_sha256':sha(Path(__file__)),'classes':classes,
        'policy':'Evaluate all 12 frozen settings. No tuning, early stopping, feature ranking or selection uses held-out outcomes.',
        'preprocessing':'Fit constant-feature removal and logistic scaling on 2002 training participants only; no missing calls permitted.',
        'starting_inventory':'Pooled MAF filtering used the full 2503 cohort before ML splitting; this is disclosed.',
        'uncertainty':'Point estimates only; confidence intervals have not been calculated.'}
    manifest=out/'evaluation_policy.json';text=json.dumps(provenance,sort_keys=True,indent=2)+'\n'
    if manifest.exists():assert manifest.read_text()==text,'Incomplete evaluation has different provenance'
    manifest.write_text(text)
    metrics=[];class_rows=[];confusion_rows=[];fingerprints={}
    for scope,nfeatures in [('gene',877),('flank1Mb',20943)]:
        base=p/f'analysis/ML/genotypes/combined_{scope}_ALT'
        features=read(Path(str(base)+'.features.tsv'));assert len(features)==nfeatures
        ids=[];data=[]
        with Path(str(base)+'.raw').open() as f:
            assert next(f).split()[6:]==[r['raw_column'] for r in features]
            for line in f:
                values=line.split();fid,iid=values[:2]
                assert iid in lookup and fid==lookup[iid]['FID'] and len(values)==6+nfeatures
                x=np.asarray(values[6:],dtype=np.float32)
                assert np.isfinite(x).all() and np.isin(x,[0,1,2]).all()
                ids.append(iid);data.append(x)
        assert len(ids)==len(set(ids))==2503 and set(ids)==set(lookup)
        X=np.stack(data);del data
        train_mask=np.array([lookup[i]['PARTITION']=='train' for i in ids])
        test_mask=~train_mask
        y=np.array([classes.index(lookup[i]['SUPERPOP']) for i in ids])
        assert train_mask.sum()==2002 and test_mask.sum()==501
        test_ids=[i for i,m in zip(ids,test_mask) if m]
        for setting in [r for r in configurations if r['dataset'].endswith('_'+scope)]:
            dataset=setting['dataset'];family=setting['model'];locus=dataset.rsplit('_',1)[0]
            cols=np.array([j for j,r in enumerate(features) if locus=='combined' or r['gene_region']==locus])
            assert len(cols)==expected[dataset]
            subset=X[:,cols];name=dataset+'_'+family
            print(f'FITTING FROZEN MODEL: {name}; training=2002; test=501; features={len(cols)}',flush=True)
            start=time.monotonic()
            if family=='logistic':
                model=make_pipeline(VarianceThreshold(),StandardScaler(),
                    LogisticRegression(C=setting['parameters']['C'],solver='lbfgs',max_iter=3000,tol=1e-4))
            else:
                model=make_pipeline(VarianceThreshold(),XGBClassifier(**setting['parameters'],
                    learning_rate=0.05,subsample=1.0,colsample_bytree=1.0,reg_lambda=1.0,
                    objective='multi:softprob',num_class=5,eval_metric='mlogloss',
                    tree_method='hist',device='cpu',n_jobs=4,random_state=20261009))
            with warnings.catch_warnings(),threadpool_limits(limits=4):
                warnings.simplefilter('error',ConvergenceWarning)
                model.fit(subset[train_mask],y[train_mask])
                prob=model.predict_proba(subset[test_mask])
            assert prob.shape==(501,5) and np.isfinite(prob).all() and (prob>=0).all()
            assert np.allclose(prob.sum(axis=1),1,atol=1e-5)
            pred=prob.argmax(axis=1);truth=y[test_mask]
            model_path=out/'models'/f'{name}.joblib';joblib.dump(model,model_path,compress=3)
            restored=joblib.load(model_path)
            with threadpool_limits(limits=4):again=restored.predict_proba(subset[test_mask])
            assert np.allclose(prob,again,rtol=1e-7,atol=1e-8),'Model serialization changed predictions'
            prediction_rows=[]
            for j,iid in enumerate(test_ids):
                r=dict(IID=iid,FAMILY_GROUP=lookup[iid]['FAMILY_GROUP'],
                    true_superpopulation=classes[truth[j]],predicted_superpopulation=classes[pred[j]])
                r.update({f'probability_{c}':float(prob[j,k]) for k,c in enumerate(classes)})
                prediction_rows.append(r)
            pred_path=out/'predictions'/f'{name}.tsv';write(pred_path,prediction_rows)
            # Independently reconstruct the confusion matrix from saved predictions.
            saved=read(pred_path);cm=np.zeros((5,5),dtype=int)
            assert len(saved)==501 and {r['IID'] for r in saved}==set(test_ids)
            for r in saved:cm[classes.index(r['true_superpopulation']),classes.index(r['predicted_superpopulation'])]+=1
            assert np.array_equal(cm,confusion_matrix(truth,pred,labels=range(5)))
            tp=np.diag(cm);support=cm.sum(axis=1);predicted=cm.sum(axis=0)
            precision=np.divide(tp,predicted,out=np.zeros(5),where=predicted!=0)
            recall=tp/support
            f1=np.divide(2*precision*recall,precision+recall,out=np.zeros(5),where=(precision+recall)!=0)
            sr=precision_recall_fscore_support(truth,pred,labels=range(5),zero_division=0)
            assert np.allclose(precision,sr[0]) and np.allclose(recall,sr[1]) and np.allclose(f1,sr[2])
            accuracy=float(tp.sum()/501);balanced=float(recall.mean());macro=float(f1.mean());weighted=float((f1*support).sum()/501)
            assert np.isclose(accuracy,accuracy_score(truth,pred)) and np.isclose(balanced,balanced_accuracy_score(truth,pred))
            assert np.isclose(macro,f1_score(truth,pred,average='macro')) and np.isclose(weighted,f1_score(truth,pred,average='weighted'))
            metrics.append(dict(dataset=dataset,model=family,configuration=setting['configuration'],training_samples=2002,
                test_samples=501,candidate_features=len(cols),retained_features=int(model[0].get_support().sum()),
                accuracy=accuracy,balanced_accuracy=balanced,macro_F1=macro,weighted_F1=weighted,
                elapsed_seconds=round(time.monotonic()-start,2)))
            for k,c in enumerate(classes):
                class_rows.append(dict(dataset=dataset,model=family,population=c,test_samples=int(support[k]),
                    precision=float(precision[k]),recall=float(recall[k]),F1=float(f1[k])))
                for j,d in enumerate(classes):confusion_rows.append(dict(dataset=dataset,model=family,true_population=c,predicted_population=d,count=int(cm[k,j])))
            feature_rows=[dict(features[j],retained_for_fitted_model=int(model[0].get_support()[k])) for k,j in enumerate(cols)]
            feature_path=out/'features'/f'{name}.tsv';write(feature_path,feature_rows)
            for file in [model_path,pred_path,feature_path]:fingerprints[str(file.relative_to(out))]=sha(file)
            write(out/'heldout_model_metrics.tsv',metrics);write(out/'heldout_population_metrics.tsv',class_rows)
            write(out/'heldout_confusion_matrices.tsv',confusion_rows)
            print(f'PASS: {name}; accuracy={accuracy:.4f}; macro F1={macro:.4f}; predictions and reload checked',flush=True)
            del subset,model,restored
        del X
    assert len(metrics)==12 and len(class_rows)==60 and len(confusion_rows)==300
    for file in ['heldout_model_metrics.tsv','heldout_population_metrics.tsv','heldout_confusion_matrices.tsv']:
        fingerprints[file]=sha(out/file)
    (out/'EVALUATION_COMPLETE.json').write_text(json.dumps({'models':12,'predictions_per_model':501,
        'policy_sha256':sha(manifest),'output_sha256':fingerprints},indent=2)+'\n')
    print('\nHELD-OUT EVALUATION CHECKS PASSED: 12 frozen models; 501 predictions per model.')
    print('All saved predictions, confusion matrices and reported metrics reconcile.')
    print('Model settings were not retuned. Confidence intervals and SHAP remain pending.')
    print(f'Output: {out}')

if __name__=='__main__':main()
