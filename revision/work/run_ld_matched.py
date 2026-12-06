"""Fixed-setting classification with repeated, count-matched LD-pruned panels.
Default writes/verifies panel plan. --execute fits the 180 planned models.
"""
import argparse
import json
import os
from pathlib import Path
import random
import warnings
from brca_matched_markers import rows, sha, require, write_tsv, put_json


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', type=Path, required=True)
    parser.add_argument('--analysis', type=Path, required=True)
    parser.add_argument('--execute', action='store_true')
    args = parser.parse_args()
    project, analysis = args.project.resolve(), args.analysis.resolve()
    out = analysis/'ld_control/classification'
    out.mkdir(exist_ok=True)
    complete = json.loads((analysis/'ld_control/LD_COMPLETE.json').read_text())
    require(complete['policy_sha256'] == sha(analysis/'ld_control/policy.json'), 'LD policy changed')
    for name, digest in complete['outputs_sha256'].items():
        require(sha(analysis/'ld_control'/name) == digest, 'LD outputs changed')
    original = json.loads((analysis/'protocol.json').read_text())
    for name, digest in original['sources'].items():
        require(sha(project/name) == digest, 'Original input changed: '+name)
    quota = complete['matched_quotas']
    require(quota == {'BRCA1':57, 'BRCA2':29}, 'Unexpected quotas; review before running')
    features = rows(project/'analysis/ML/genotypes/combined_flank1Mb_ALT.features.tsv')
    index = {r['variant_ID']:i for i,r in enumerate(features)}
    kept = rows(analysis/'ld_control/retained_variants.tsv')
    panels = []
    for draw in range(1,31):
        for code, kind in enumerate(['gene','extended','flank_only']):
            rng = random.Random(20261204+10*draw+code)
            cols = []
            for locus in ['BRCA1','BRCA2']:
                pool = [index[r['variant_ID']] for r in kept if r['inventory']==kind and r['locus']==locus]
                require(len(pool)==len(set(pool)), 'Duplicated retained IDs')
                cols.extend(rng.sample(pool,quota[locus]))
            cols.sort()
            require(len(cols)==len(set(cols))==86, 'Panel size')
            if kind=='flank_only':
                require(all(features[i]['within_gene_boundaries']=='0' for i in cols), 'Flank/gene overlap')
            panels.append((f'{kind}_{draw:03d}',kind,draw,cols))
    policy = dict(script_sha256=sha(Path(__file__)), helpers_sha256=sha(Path(__file__).with_name('brca_matched_markers.py')),
        ld_complete_sha256=sha(analysis/'ld_control/LD_COMPLETE.json'), original_protocol_sha256=sha(analysis/'protocol.json'),
        quotas=quota, draws=30, panel_seed=20261204, model_seed=20261009,
        modelling='Freeze original settings: logistic C=.1; XGBoost depth3/250trees/lr.05. Training-only constant removal and logistic scaling. Same 2002/501 family allocation.',
        interpretation='Fixed-inventory, fixed-split sensitivity using pooled-training LD pruning at r2=.2 within 500kb. Not ancestry-specific LD control, training-only ascertainment or external validation.',
        panel_sampling='Sample each inventory separately without replacement within locus. Repeated draws may overlap or duplicate; they are not independent participant cohorts. Gene BRCA1 uses all 57 retained variants; BRCA2 samples 29 of 30.',
        outstanding='Paired bootstrap, residual LD assessment and feature-ranking stability are separate analyses.')
    file = out/'policy.json'
    if file.exists():
        require(json.loads(file.read_text())==policy, 'Classification policy differs')
    else:
        put_json(file,policy)
    write_tsv(out/'panel_variants.tsv', [dict(panel_id=pid,panel_type=kind,draw=d,extended_column=i,
        variant_ID=features[i]['variant_ID'],locus=features[i]['gene_region']) for pid,kind,d,cols in panels for i in cols])
    print('PASS: 90 planned LD-pruned panels, each 57 BRCA1 + 29 BRCA2 variants.',flush=True)
    if not args.execute:
        print('PREPARATION COMPLETE. No models fitted.',flush=True)
        return
    for name in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:
        os.environ[name]='4'
    import numpy as np
    from importlib.metadata import version
    from sklearn.pipeline import make_pipeline
    from sklearn.feature_selection import VarianceThreshold
    from sklearn.preprocessing import StandardScaler
    from sklearn.linear_model import LogisticRegression
    from sklearn.exceptions import ConvergenceWarning
    from sklearn.metrics import accuracy_score,f1_score
    from xgboost import XGBClassifier
    from threadpoolctl import threadpool_limits
    environment = dict(packages={n:version(n) for n in ['numpy','scikit-learn','xgboost']})
    envpath=out/'environment.json'
    if envpath.exists():
        require(json.loads(envpath.read_text())==environment,'Environment changed')
    put_json(envpath,environment)
    split=rows(project/'metadata/ML/splits/sample_split_assignments.tsv')
    lookup={r['IID']:r for r in split}
    require(len(lookup)==2503,'Sample count')
    ids,matrix=[],[]
    with (project/'analysis/ML/genotypes/combined_flank1Mb_ALT.raw').open() as f:
        require(next(f).split()[6:]==[r['raw_column'] for r in features],'Feature order')
        for line in f:
            v=line.split(); require(v[1] in lookup and v[0]==lookup[v[1]]['FID'],'Sample identity')
            x=np.asarray(v[6:],dtype=np.float32)
            require(len(x)==20943 and np.isfinite(x).all() and np.isin(x,[0,1,2]).all(),'Dosages')
            ids.append(v[1]);matrix.append(x)
    require(len(ids)==len(set(ids))==2503,'Duplicate/missing samples')
    X=np.stack(matrix);del matrix
    train=np.array([lookup[i]['PARTITION']=='train' for i in ids]);test=~train
    require(train.sum()==2002 and test.sum()==501,'Split sizes')
    require({lookup[i]['FAMILY_GROUP'] for i,t in zip(ids,train) if t}.isdisjoint(
        {lookup[i]['FAMILY_GROUP'] for i,t in zip(ids,test) if t}),'Family leakage')
    classes=['AFR','AMR','EAS','EUR','SAS'];y=np.array([classes.index(lookup[i]['SUPERPOP']) for i in ids])
    results=[]
    for pid,kind,draw,cols in panels:
        data=X[:,cols];af=data[train].mean(axis=0)/2;maf=np.minimum(af,1-af)
        for family in ['logistic','xgboost']:
            checkpoint=out/(pid+'_'+family+'.json');predfile=out/(pid+'_'+family+'_predictions.tsv')
            if checkpoint.exists():
                result=json.loads(checkpoint.read_text())
                require(sha(predfile)==result['predictions_sha256'],'Prediction checkpoint changed')
                results.append(result);continue
            if family=='logistic':
                model=make_pipeline(VarianceThreshold(),StandardScaler(),LogisticRegression(C=.1,solver='lbfgs',max_iter=3000,tol=1e-4))
            else:
                model=make_pipeline(VarianceThreshold(),XGBClassifier(max_depth=3,n_estimators=250,learning_rate=.05,
                    subsample=1.,colsample_bytree=1.,reg_lambda=1.,objective='multi:softprob',num_class=5,
                    eval_metric='mlogloss',tree_method='hist',device='cpu',n_jobs=4,random_state=20261009))
            print('FITTING:',pid,family,flush=True)
            with warnings.catch_warnings(),threadpool_limits(limits=4):
                warnings.simplefilter('error',ConvergenceWarning)
                model.fit(data[train],y[train]);prob=model.predict_proba(data[test])
            require(np.array_equal(model.classes_,np.arange(5)) and prob.shape==(501,5)
                    and np.isfinite(prob).all() and np.allclose(prob.sum(axis=1),1,atol=1e-5),'Probabilities')
            pred=prob.argmax(axis=1)
            result=dict(panel_id=pid,panel_type=kind,draw=draw,model=family,candidate_features=86,
                retained_features=int(model[0].get_support().sum()),training_MAF_mean=float(maf.mean()),
                accuracy=float(accuracy_score(y[test],pred)),macro_F1=float(f1_score(y[test],pred,average='macro')))
            write_tsv(predfile,[dict(IID=iid,FAMILY_GROUP=lookup[iid]['FAMILY_GROUP'],true_label=lookup[iid]['SUPERPOP'],
                predicted_label=classes[int(pred[j])],**{'prob_'+c:float(prob[j,k]) for k,c in enumerate(classes)})
                for j,iid in enumerate([i for i,t in zip(ids,test) if t])])
            result['predictions_sha256']=sha(predfile);put_json(checkpoint,result)
            results.append(result);write_tsv(out/'metrics.tsv',results)
            print(f"PASS: {pid} {family}; accuracy={result['accuracy']:.6f}; macro F1={result['macro_F1']:.6f}",flush=True)
    require(len(results)==180,'Incomplete model run')
    write_tsv(out/'metrics.tsv',results)
    put_json(out/'COMPLETE.json',dict(models=180,policy_sha256=sha(file),metrics_sha256=sha(out/'metrics.tsv')))
    print('LD-MATCHED CLASSIFICATION COMPLETE: 180 fits. Paired uncertainty and ranking analyses remain outstanding.',flush=True)


if __name__=='__main__':
    main()
