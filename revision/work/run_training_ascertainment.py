"""Fitting-partition-only MAF/missingness sensitivity with frozen settings.

plan: verify exports and record partition-specific feature counts; pilot: both
combined inventories, fold1 plus heldout, two models (8 fits); run: six original
inventories, five folds plus heldout, two models (72 fits). No retuning.
"""
import os
for n in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[n]='4'
import argparse
import json
from pathlib import Path
import time
import warnings
import numpy as np
from brca_matched_markers import rows,sha,require,write_tsv,put_json

CLASSES=['AFR','AMR','EAS','EUR','SAS']


def eligibility(X,indices):
    """Integer-count implementation: called minor AF >= .01, missing <= .05."""
    called=np.zeros(X.shape[1],dtype=np.int64)
    alt=np.zeros_like(called)
    for start in range(0,X.shape[1],4096):
        end=min(start+4096,X.shape[1])
        block=X[np.ix_(indices,np.arange(start,end))]
        valid=block!=255
        called[start:end]=valid.sum(axis=0)
        alt[start:end]=np.where(valid,block,0).sum(axis=0,dtype=np.int64)
    minor=np.minimum(alt,2*called-alt)
    keep=(called>0)&(minor*100>=2*called)&((len(indices)-called)*20<=len(indices))
    maf=np.divide(minor,2*called,out=np.full(len(called),np.nan),where=called>0)
    missing=(len(indices)-called)/len(indices)
    return keep,maf,missing


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--project',required=True,type=Path)
    ap.add_argument('--analysis',required=True,type=Path)
    ap.add_argument('--stage',choices=['plan','pilot','run'],default='plan')
    args=ap.parse_args()
    project,base=args.project.resolve(),args.analysis.resolve()
    prep=base/'training_ascertainment';out=prep/'sensitivity';out.mkdir(exist_ok=True)
    extraction=json.loads((prep/'EXTRACTION_COMPLETE.json').read_text())
    require(extraction['policy_sha256']==sha(prep/'extraction_policy.json'),'Extraction policy changed')
    exports={}
    for locus in ['BRCA1','BRCA2']:
        record=json.loads((prep/f'{locus}_export_complete.json').read_text())
        require(record['policy_sha256']==sha(prep/'extraction_policy.json'),'Export policy changed')
        for name,digest in record['outputs_sha256'].items():require(sha(prep/name)==digest,'Export changed: '+name)
        exports[locus]=record
    original=json.loads((base/'protocol.json').read_text())
    for name,digest in original['sources'].items():require(sha(project/name)==digest,'Original input changed: '+name)
    splitpath=project/'metadata/ML/splits/sample_split_assignments.tsv'
    split=rows(splitpath);ids=[r['IID'] for r in split];lookup={r['IID']:r for r in split}
    require(len(ids)==len(set(ids))==2503,'Participant uniqueness')
    train=np.array([r['PARTITION']=='train' for r in split]);test=~train
    require(train.sum()==2002 and test.sum()==501,'Split counts')
    require({r['FAMILY_GROUP'] for r in split if r['PARTITION']=='train'}.isdisjoint(
        {r['FAMILY_GROUP'] for r in split if r['PARTITION']=='test'}),'Family leakage')
    fold=np.array([int(r['TRAINING_VALIDATION_FOLD']) if r['PARTITION']=='train' else 0 for r in split])
    features=[];locus_features={}
    for locus in ['BRCA1','BRCA2']:
        locus_features[locus]=rows(prep/f'{locus}_features.tsv')
        features.extend(locus_features[locus])
    require(len(features)==99141 and len({r['variant_ID'] for r in features})==99141,'Pre-MAF variant counts')
    # Byte storage keeps the complete candidate matrix near 250 MB; 255 is NA.
    X=np.empty((2503,len(features)),dtype=np.uint8)
    sample_index={iid:i for i,iid in enumerate(ids)}
    offset=0
    for locus in ['BRCA1','BRCA2']:
        fs=locus_features[locus];seen=set()
        print('LOADING PRE-MAF DOSAGES:',locus,flush=True)
        with (prep/f'{locus}_preMAF_ALT.raw').open() as f:
            require(next(f).split()[6:]==[r['variant_ID']+'_'+r['ALT'] for r in fs],'ALT dosage-column order')
            for line in f:
                values=line.split();fid,iid=values[:2]
                require(iid in lookup and iid not in seen and fid==lookup[iid]['FID'],'Genotype sample identity')
                seen.add(iid)
                require(len(values)==len(fs)+6,'Malformed genotype row')
                dosages=np.asarray([v if v!='NA' else 'nan' for v in values[6:]],dtype=np.float32)
                require((np.isnan(dosages)|np.isin(dosages,[0,1,2])).all(),'Invalid genotype value')
                X[sample_index[iid],offset:offset+len(fs)]=np.nan_to_num(dosages,nan=255).astype(np.uint8)
        require(seen==set(ids),'Exported participant coverage')
        offset+=len(fs)
    original_features=rows(project/'analysis/ML/genotypes/combined_flank1Mb_ALT.features.tsv')
    old_ids={r['variant_ID'] for r in original_features}
    new_index={r['variant_ID']:i for i,r in enumerate(features)}
    require(old_ids<=new_index.keys(),'Original variants missing')
    # Provenance audit only: test genotypes here reconstruct the OLD published
    # inventory. This audit mask is never used to select new fitting features.
    old_mask,_,_=eligibility(X,np.arange(2503))
    require({r['variant_ID'] for r,k in zip(features,old_mask) if k}==old_ids,
            'Full-cohort threshold audit did not recover original inventory')
    oldcols=[new_index[r['variant_ID']] for r in original_features]
    with (project/'analysis/ML/genotypes/combined_flank1Mb_ALT.raw').open() as f:
        require(next(f).split()[6:]==[r['raw_column'] for r in original_features],'Original header')
        for line in f:
            v=line.split();expected=np.asarray(v[6:],dtype=np.float32)
            require(np.array_equal(X[sample_index[v[1]],oldcols].astype(np.float32),expected),'Original/exported genotypes disagree')
    print('PASS: old full-cohort inventory and every original extended-region dosage reproduced from pre-MAF exports.',flush=True)
    datasets={}
    for scope in ['gene','flank1Mb']:
        for locus in ['combined','BRCA1','BRCA2']:
            datasets[f'{locus}_{scope}']=np.array([i for i,r in enumerate(features)
                if (locus=='combined' or r['gene_region']==locus) and
                   (scope=='flank1Mb' or int(r['within_gene_boundaries'])==1)],dtype=int)
    partitions={f'fold{f}':(np.flatnonzero(train&(fold!=f)),np.flatnonzero(train&(fold==f))) for f in range(1,6)}
    partitions['heldout']=(np.flatnonzero(train),np.flatnonzero(test))
    masks={};counts=[];feature_records=[]
    for name,(fitting,validation) in partitions.items():
        require({split[i]['FAMILY_GROUP'] for i in fitting}.isdisjoint(split[i]['FAMILY_GROUP'] for i in validation),'Partition family leakage')
        require(not np.any(test[fitting]),'Held-out participant in fitting set')
        keep,maf,missing=eligibility(X,fitting)
        masks[name]=keep
        for dataset,candidates in datasets.items():
            chosen=candidates[keep[candidates]]
            previous={features[i]['variant_ID'] for i in candidates if features[i]['variant_ID'] in old_ids}
            current={features[i]['variant_ID'] for i in chosen}
            require(len(chosen)>0,'No eligible predictors')
            counts.append(dict(dataset=dataset,partition=name,fitting_samples=len(fitting),evaluation_samples=len(validation),
                preMAF_candidates=len(candidates),eligible_features=len(chosen),original_features=len(previous),
                shared_with_original=len(current&previous),newly_eligible=len(current-previous),excluded_original=len(previous-current)))
        feature_records.extend(dict(partition=name,variant_ID=features[i]['variant_ID'],locus=features[i]['gene_region'],
            within_gene_boundaries=features[i]['within_gene_boundaries'],fitting_MAF=float(maf[i]),
            fitting_missing_fraction=float(missing[i])) for i in np.flatnonzero(keep))
    write_tsv(out/'partition_feature_counts.tsv',counts)
    write_tsv(out/'partition_eligible_variants.tsv',feature_records)
    selected=rows(project/'analysis/ML/training_CV/CV_selected_configurations.tsv')
    for r in selected:
        require(r['configuration']==({'logistic':'LR_C0.1','xgboost':'XGB_d3_n250'}[r['model']]),'Original selected settings changed')
    policy=dict(script_sha256=sha(Path(__file__)),helper_sha256=sha(Path(__file__).with_name('brca_matched_markers.py')),
        extraction_complete_sha256=sha(prep/'EXTRACTION_COMPLETE.json'),split_sha256=sha(splitpath),
        filtering='Within each fitting partition: MAF>=.01 among called diploid genotypes and variant missingness<=.05. Integer allele-count inequalities; no evaluation samples enter masks.',
        original_inventory_audit='Full-cohort threshold audit and original dosage checks are provenance checks only; this mask never selects new fitting features.',
        preprocessing='Training-only mean imputation if missing; training-only constant-feature removal; logistic scaling fitted within partition. Original cohort retained; sample-level sequencing QC not rerun.',
        model_settings='Freeze original C=.1 logistic; XGBoost depth3/250trees/lr.05,seed20261009. No retuning; original CV selections treated as fixed, so not a fully nested discovery/tuning pipeline.',
        outcomes='Original super-population labels, same family-aware split and fold assignments; six original inventories. Fold metrics descriptive, not independent validation; original held-out set already inspected.',
        eligible_variants_sha256=sha(out/'partition_eligible_variants.tsv'),feature_counts_sha256=sha(out/'partition_feature_counts.tsv'),
        limitations='Sensitivity to fitting-only filtering within fixed upstream variant-type selection and cohort. Does not replace independent validation or repeated outer splits; new inventories have different sizes.')
    policy_path=out/'policy.json'
    if policy_path.exists():require(json.loads(policy_path.read_text())==policy,'Ascertainment policy changed')
    else:put_json(policy_path,policy)
    print('PASS: fitting-only eligibility recorded for five folds and final training partition.',flush=True)
    if args.stage=='plan':
        print('PLAN COMPLETE. No models fitted.',flush=True);return
    from importlib.metadata import version
    from sklearn.impute import SimpleImputer
    from sklearn.feature_selection import VarianceThreshold
    from sklearn.preprocessing import StandardScaler
    from sklearn.pipeline import make_pipeline
    from sklearn.linear_model import LogisticRegression
    from sklearn.exceptions import ConvergenceWarning
    from sklearn.metrics import accuracy_score,f1_score
    from xgboost import XGBClassifier
    from threadpoolctl import threadpool_limits
    import joblib
    environment=dict(packages={n:version(n) for n in ['numpy','scikit-learn','xgboost','joblib']})
    envpath=out/'environment.json'
    if envpath.exists():require(json.loads(envpath.read_text())==environment,'Environment changed')
    else:put_json(envpath,environment)
    if args.stage=='run':require(json.loads((out/'PILOT_PASSED.json').read_text())['policy_sha256']==sha(policy_path),'Pilot required')
    y=np.array([CLASSES.index(r['SUPERPOP']) for r in split])
    old_metrics={(r['dataset'],r['model']):r for r in rows(project/'analysis/ML/heldout/heldout_model_metrics.tsv')}
    old_cv={(r['dataset'],r['model'],r['configuration'],int(r['fold'])):r for r in rows(project/'analysis/ML/training_CV/CV_fold_scores.tsv')}
    scores=[];fitdir=out/'fits';fitdir.mkdir(exist_ok=True)
    for dataset,candidates in datasets.items():
        if args.stage=='pilot' and dataset not in ['combined_gene','combined_flank1Mb']:continue
        for partition,(fitting,validation) in partitions.items():
            if args.stage=='pilot' and partition not in ['fold1','heldout']:continue
            cols=candidates[masks[partition][candidates]]
            data=X[:,cols].astype(np.float32);data[data==255]=np.nan
            for family in ['logistic','xgboost']:
                name=f'{dataset}_{partition}_{family}'
                checkpoint=fitdir/(name+'.complete.json');predfile=fitdir/(name+'_predictions.tsv');modelpath=fitdir/(name+'.joblib')
                if checkpoint.exists():
                    saved=json.loads(checkpoint.read_text());require(saved['policy_sha256']==sha(policy_path),'Fit policy changed')
                    for filename,digest in saved['files'].items():require(sha(fitdir/filename)==digest,'Fit output changed')
                    result=saved['result'];print('RESUME:',name,flush=True)
                else:
                    print('FITTING:',name,'features=',len(cols),flush=True);start=time.monotonic()
                    if family=='logistic':
                        model=make_pipeline(SimpleImputer(strategy='mean'),VarianceThreshold(),StandardScaler(),
                            LogisticRegression(C=.1,solver='lbfgs',max_iter=3000,tol=1e-4))
                    else:
                        model=make_pipeline(SimpleImputer(strategy='mean'),VarianceThreshold(),XGBClassifier(
                            max_depth=3,n_estimators=250,learning_rate=.05,subsample=1.,colsample_bytree=1.,reg_lambda=1.,
                            objective='multi:softprob',num_class=5,eval_metric='mlogloss',tree_method='hist',device='cpu',n_jobs=4,random_state=20261009))
                    with warnings.catch_warnings(),threadpool_limits(limits=4):
                        warnings.simplefilter('error',ConvergenceWarning)
                        model.fit(data[fitting],y[fitting]);prob=model.predict_proba(data[validation])
                    require(np.array_equal(model.classes_,np.arange(5)) and prob.shape==(len(validation),5)
                        and np.isfinite(prob).all() and np.allclose(prob.sum(axis=1),1,atol=1e-5),'Prediction probabilities')
                    require(np.isfinite(model[0].statistics_).all(),'Imputation learned an empty-feature statistic')
                    pred=prob.argmax(axis=1)
                    result=dict(dataset=dataset,partition=partition,model=family,fitting_samples=len(fitting),evaluation_samples=len(validation),
                        eligible_features=len(cols),retained_features=int(model[1].get_support().sum()),
                        accuracy=float(accuracy_score(y[validation],pred)),macro_F1=float(f1_score(y[validation],pred,average='macro',zero_division=0)),
                        elapsed_seconds=round(time.monotonic()-start,2))
                    if partition=='heldout':previous=old_metrics[(dataset,family)]
                    else:previous=old_cv[(dataset,family,{'logistic':'LR_C0.1','xgboost':'XGB_d3_n250'}[family],int(partition[-1]))]
                    for m in ['accuracy','macro_F1']:
                        result['original_'+m]=float(previous[m]);result[m+'_minus_original']=result[m]-float(previous[m])
                    write_tsv(predfile,[dict(IID=ids[i],FAMILY_GROUP=split[i]['FAMILY_GROUP'],true_label=CLASSES[y[i]],
                        predicted_label=CLASSES[int(pred[j])],**{'prob_'+c:float(prob[j,k]) for k,c in enumerate(CLASSES)})
                        for j,i in enumerate(validation)])
                    joblib.dump(dict(model=model,variant_ID=[features[i]['variant_ID'] for i in cols],
                        fitting_IID=[ids[i] for i in fitting],evaluation_IID=[ids[i] for i in validation]),modelpath,compress=3)
                    put_json(checkpoint,dict(policy_sha256=sha(policy_path),result=result,files={f.name:sha(f) for f in [predfile,modelpath]}))
                scores.append(result)
                write_tsv(out/('pilot_metrics.tsv' if args.stage=='pilot' else 'metrics.tsv'),scores)
                print(f"PASS: {name}; accuracy={result['accuracy']:.6f}; macro F1={result['macro_F1']:.6f}",flush=True)
    require(len(scores)==(8 if args.stage=='pilot' else 72),'Fit count')
    marker='PILOT_PASSED.json' if args.stage=='pilot' else 'ASCERTAINMENT_COMPLETE.json'
    put_json(out/marker,dict(policy_sha256=sha(policy_path),fit_references=len(scores),models_retuned=False,
        metrics_sha256=sha(out/('pilot_metrics.tsv' if args.stage=='pilot' else 'metrics.tsv'))))
    print('ASCERTAINMENT PILOT PASSED' if args.stage=='pilot' else 'TRAINING-ONLY FILTERING RUN COMPLETE: 72 fits; paired uncertainty remains outstanding.',flush=True)


if __name__=='__main__':main()
