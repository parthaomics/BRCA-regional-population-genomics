"""Ten additional pedigree-aware splits with fitting-only variant ascertainment.

plan freezes split assignments before model evaluation; pilot fits combined
gene/extended inventories on repeat1 (4 fits); run fits six inventories on all
ten repeats (120 fits). Original hyperparameters remain frozen; no retuning.
"""
import os
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='4'
import argparse
from collections import defaultdict
import json
from pathlib import Path
import random
import time
import warnings
import numpy as np
from brca_matched_markers import rows,sha,require,write_tsv,put_json
from run_training_ascertainment import eligibility

CLASSES=['AFR','AMR','EAS','EUR','SAS']
SEEDS=list(range(20261210,20261220))


def allocate(groups,seed):
    """Original script65 population-stratified five-bin greedy allocator."""
    rng=random.Random(seed);assigned={}
    for pop in CLASSES:
        pool=sorted(g for g,rs in groups.items() if rs[0]['SUPERPOP']==pop)
        rng.shuffle(pool);pool.sort(key=lambda g:len(groups[g]),reverse=True)
        sizes=[0]*5
        for group in pool:
            candidates=[i for i,n in enumerate(sizes) if n==min(sizes)]
            chosen=rng.choice(candidates);assigned[group]=chosen;sizes[chosen]+=len(groups[group])
    return assigned


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--project',required=True,type=Path)
    ap.add_argument('--analysis',required=True,type=Path)
    ap.add_argument('--stage',choices=['plan','pilot','run'],default='plan')
    args=ap.parse_args()
    project,base=args.project.resolve(),args.analysis.resolve()
    require(project!=base and project not in base.parents,'Separate outputs required')
    prep=base/'training_ascertainment';out=base/'repeated_splits';out.mkdir(exist_ok=True)
    original=json.loads((base/'protocol.json').read_text())
    splitpath=project/'metadata/ML/splits/sample_split_assignments.tsv'
    require(sha(splitpath)==original['sources']['metadata/ML/splits/sample_split_assignments.tsv'],'Original split changed')
    cohort=rows(splitpath);lookup={r['IID']:r for r in cohort}
    require(len(cohort)==len(lookup)==2503 and 'NA20318' not in lookup and 'NA20317' in lookup,'Cohort')
    families=defaultdict(list)
    for r in cohort:families[r['FAMILY_GROUP']].append(r)
    require(len(families)==1822,'Family count')
    for g,rs in families.items():
        require(len({r['SUPERPOP'] for r in rs})==1,'Family crosses strata')
        require(all(int(r['SELECTED_GROUP_SIZE'])==len(rs) for r in rs),'Family size metadata')
    # The reproduction check catches changes to allocation order/tie breaking.
    reproduced=allocate(families,20261009)
    require({g for g,b in reproduced.items() if b==0}==
        {r['FAMILY_GROUP'] for r in cohort if r['PARTITION']=='test'},'Original allocation did not reproduce')
    split_records=[];counts=[];partitions={};seen=[]
    for repeat,seed in enumerate(SEEDS,1):
        assigned=allocate(families,seed)
        test_groups={g for g,b in assigned.items() if b==0}
        require(test_groups not in seen,'Duplicate repeat allocation')
        seen.append(test_groups)
        train=np.array([assigned[r['FAMILY_GROUP']]!=0 for r in cohort]);test=~train
        require(.18<=test.mean()<=.22,'Test fraction outside original tolerance')
        require({r['FAMILY_GROUP'] for r,k in zip(cohort,train) if k}.isdisjoint(test_groups),'Family leakage')
        require({r['SUPERPOP'] for r,k in zip(cohort,train) if k}==set(CLASSES)
            and {r['SUPERPOP'] for r,k in zip(cohort,test) if k}==set(CLASSES),'Absent class')
        partitions[repeat]=(np.flatnonzero(train),np.flatnonzero(test))
        split_records.extend(dict(repeat=repeat,seed=seed,FID=r['FID'],IID=r['IID'],POP=r['POP'],SUPERPOP=r['SUPERPOP'],
            FAMILY_GROUP=r['FAMILY_GROUP'],PARTITION='train' if k else 'test') for r,k in zip(cohort,train))
        for pop in ['ALL']+CLASSES:
            for label,mask in [('train',train),('test',test)]:
                rs=[r for r,k in zip(cohort,mask) if k and (pop=='ALL' or r['SUPERPOP']==pop)]
                counts.append(dict(repeat=repeat,seed=seed,partition=label,population=pop,participants=len(rs),
                    family_groups=len({r['FAMILY_GROUP'] for r in rs})))
    write_tsv(out/'sample_assignments.tsv',split_records)
    write_tsv(out/'split_counts.tsv',counts)
    extraction=json.loads((prep/'EXTRACTION_COMPLETE.json').read_text())
    require(extraction['policy_sha256']==sha(prep/'extraction_policy.json'),'Extraction policy changed')
    export_hashes={locus:sha(prep/f'{locus}_export_complete.json') for locus in ['BRCA1','BRCA2']}
    policy=dict(script_sha256=sha(Path(__file__)),filter_helper_sha256=sha(Path(__file__).with_name('run_training_ascertainment.py')),
        utility_helper_sha256=sha(Path(__file__).with_name('brca_matched_markers.py')),
        original_allocator_sha256=sha(project/'scripts/65_make_grouped_splits.py'),
        original_split_sha256=sha(splitpath),export_manifest_sha256=export_hashes,
        seeds=SEEDS,fixed_test_bin=0,original_allocation_reproduced=True,
        allocation='Original script65 allocator: within super-population shuffle sorted family IDs, stable-sort largest first, assign intact groups to a currently smallest of five bins with random ties. Bin0 held out.',
        repeats='Ten new overlapping within-cohort allocations; not independent cohorts, external validation or independent replications. No seeds or results discarded based on performance.',
        filtering='Each repeat: MAF>=.01 among called genotypes and variant missingness<=.05, calculated on its training participants only, starting from pre-MAF regional exports.',
        preprocessing='Mean imputation, constant-feature removal, logistic scaling learned from each repeat training partition only.',
        model='Freeze original C=.1 logistic and XGBoost depth3/250trees/lr.05,seed20261009; no inner tuning. Settings were developed in the original cohort, so this is fixed-setting allocation sensitivity, not nested unbiased model-development evaluation.',
        scope='Six original full inventories, two algorithms, ten repeats =120 fits. Does not repeat marker-count matching, LD pruning or SHAP stability under every new allocation.',
        interpretation='Report per-repeat paired extended-minus-gene contrasts and descriptive mean/SD/range. Do not treat repeat SD as a CI or use independent-sample tests across these overlapping splits.',
        assignment_sha256=sha(out/'sample_assignments.tsv'),split_counts_sha256=sha(out/'split_counts.tsv'))
    policy_path=out/'policy.json'
    if policy_path.exists():require(json.loads(policy_path.read_text())==policy,'Repeated-split protocol differs')
    else:put_json(policy_path,policy)
    print('PASS: original allocator reproduced; 10 new allocations frozen; 1822 family groups stay intact.',flush=True)
    for r in counts:
        if r['population']=='ALL' and r['partition']=='test':
            print(f"repeat{r['repeat']:02d}: test={r['participants']} participants / {r['family_groups']} families",flush=True)
    if args.stage=='plan':
        print('SPLIT PLAN COMPLETE. No genotype values read and no models fitted.',flush=True);return
    for locus in ['BRCA1','BRCA2']:
        record=json.loads((prep/f'{locus}_export_complete.json').read_text())
        for filename,digest in record['outputs_sha256'].items():require(sha(prep/filename)==digest,'Export changed: '+filename)
    features=[];locus_features={}
    for locus in ['BRCA1','BRCA2']:
        locus_features[locus]=rows(prep/f'{locus}_features.tsv');features.extend(locus_features[locus])
    require(len(features)==99141 and len({r['variant_ID'] for r in features})==99141,'Candidate variant count')
    X=np.empty((2503,len(features)),dtype=np.uint8)
    sample_index={r['IID']:i for i,r in enumerate(cohort)};offset=0
    for locus in ['BRCA1','BRCA2']:
        print('LOADING PRE-MAF DOSAGES:',locus,flush=True)
        fs=locus_features[locus];seen_ids=set()
        with (prep/f'{locus}_preMAF_ALT.raw').open() as f:
            require(next(f).split()[6:]==[r['variant_ID']+'_'+r['ALT'] for r in fs],'Allele/feature order')
            for line in f:
                v=line.split();fid,iid=v[:2]
                require(iid in lookup and iid not in seen_ids and fid==lookup[iid]['FID'] and len(v)==len(fs)+6,'Genotype identity/shape')
                seen_ids.add(iid)
                x=np.asarray([value if value!='NA' else 'nan' for value in v[6:]],dtype=np.float32)
                require((np.isnan(x)|np.isin(x,[0,1,2])).all(),'Invalid genotype value')
                X[sample_index[iid],offset:offset+len(fs)]=np.nan_to_num(x,nan=255).astype(np.uint8)
        require(seen_ids==set(lookup),'Genotype sample set');offset+=len(fs)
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
    datasets={}
    for scope in ['gene','flank1Mb']:
        for locus in ['combined','BRCA1','BRCA2']:
            datasets[f'{locus}_{scope}']=np.array([i for i,r in enumerate(features) if
                (locus=='combined' or r['gene_region']==locus) and (scope=='flank1Mb' or int(r['within_gene_boundaries'])==1)])
    fitdir=out/'fits';fitdir.mkdir(exist_ok=True)
    y=np.array([CLASSES.index(r['SUPERPOP']) for r in cohort]);metrics=[];feature_counts=[]
    for repeat,(fitting,evaluation) in partitions.items():
        if args.stage=='pilot' and repeat!=1:continue
        keep,maf,missing=eligibility(X,fitting)
        write_tsv(out/f'repeat{repeat:02d}_eligible_variants.tsv',[dict(variant_ID=features[i]['variant_ID'],
            fitting_MAF=float(maf[i]),fitting_missing_fraction=float(missing[i])) for i in np.flatnonzero(keep)])
        for dataset,candidates in datasets.items():
            if args.stage=='pilot' and dataset not in ['combined_gene','combined_flank1Mb']:continue
            cols=candidates[keep[candidates]];require(len(cols)>0,'No eligible variants')
            feature_counts.append(dict(repeat=repeat,dataset=dataset,preMAF_variants=len(candidates),eligible_variants=len(cols)))
            data=X[:,cols].astype(np.float32);data[data==255]=np.nan
            for family in ['logistic','xgboost']:
                name=f'repeat{repeat:02d}_{dataset}_{family}';done=fitdir/(name+'.complete.json')
                predfile=fitdir/(name+'_predictions.tsv');modelfile=fitdir/(name+'.joblib')
                if done.exists():
                    saved=json.loads(done.read_text());require(saved['policy_sha256']==sha(policy_path),'Fit protocol changed')
                    for filename,digest in saved['files'].items():require(sha(fitdir/filename)==digest,'Fit artifact changed')
                    result=saved['result'];print('RESUME:',name,flush=True)
                else:
                    print('FITTING:',name,'features=',len(cols),flush=True);start=time.monotonic()
                    if family=='logistic':
                        model=make_pipeline(SimpleImputer(strategy='mean'),VarianceThreshold(),StandardScaler(),
                            LogisticRegression(C=.1,solver='lbfgs',max_iter=3000,tol=1e-4))
                    else:
                        model=make_pipeline(SimpleImputer(strategy='mean'),VarianceThreshold(),XGBClassifier(max_depth=3,n_estimators=250,
                            learning_rate=.05,subsample=1.,colsample_bytree=1.,reg_lambda=1.,objective='multi:softprob',num_class=5,
                            eval_metric='mlogloss',tree_method='hist',device='cpu',n_jobs=4,random_state=20261009))
                    with warnings.catch_warnings(),threadpool_limits(limits=4):
                        warnings.simplefilter('error',ConvergenceWarning)
                        model.fit(data[fitting],y[fitting]);prob=model.predict_proba(data[evaluation])
                    require(np.array_equal(model.classes_,np.arange(5)) and prob.shape==(len(evaluation),5)
                        and np.isfinite(prob).all() and np.allclose(prob.sum(axis=1),1,atol=1e-5),'Prediction probabilities')
                    require(np.isfinite(model[0].statistics_).all(),'Imputation statistics')
                    pred=prob.argmax(axis=1)
                    result=dict(repeat=repeat,seed=SEEDS[repeat-1],dataset=dataset,model=family,fitting_samples=len(fitting),
                        evaluation_samples=len(evaluation),eligible_features=len(cols),retained_features=int(model[1].get_support().sum()),
                        accuracy=float(accuracy_score(y[evaluation],pred)),macro_F1=float(f1_score(y[evaluation],pred,average='macro',zero_division=0)),
                        elapsed_seconds=round(time.monotonic()-start,2))
                    write_tsv(predfile,[dict(IID=cohort[i]['IID'],FAMILY_GROUP=cohort[i]['FAMILY_GROUP'],true_label=CLASSES[y[i]],
                        predicted_label=CLASSES[int(pred[j])],**{'prob_'+c:float(prob[j,k]) for k,c in enumerate(CLASSES)}) for j,i in enumerate(evaluation)])
                    joblib.dump(dict(model=model,variant_ID=[features[i]['variant_ID'] for i in cols],
                        fitting_IID=[cohort[i]['IID'] for i in fitting],evaluation_IID=[cohort[i]['IID'] for i in evaluation]),modelfile,compress=3)
                    put_json(done,dict(policy_sha256=sha(policy_path),result=result,files={f.name:sha(f) for f in [predfile,modelfile]}))
                metrics.append(result);write_tsv(out/('pilot_metrics.tsv' if args.stage=='pilot' else 'metrics.tsv'),metrics)
                print(f"PASS: {name}; accuracy={result['accuracy']:.6f}; macro F1={result['macro_F1']:.6f}",flush=True)
    require(len(metrics)==(4 if args.stage=='pilot' else 120),'Fit count')
    tag='pilot' if args.stage=='pilot' else 'full'
    write_tsv(out/f'{tag}_feature_counts.tsv',feature_counts)
    metricfile='pilot_metrics.tsv' if args.stage=='pilot' else 'metrics.tsv'
    put_json(out/('PILOT_PASSED.json' if args.stage=='pilot' else 'REPEATED_SPLITS_COMPLETE.json'),
        dict(policy_sha256=sha(policy_path),fits=len(metrics),metrics_sha256=sha(out/metricfile),models_retuned=False))
    print('REPEATED-SPLIT PILOT PASSED' if args.stage=='pilot' else 'REPEATED-SPLIT RUN COMPLETE: 120 fits. Cross-repeat spread is descriptive, not independent replication.',flush=True)


if __name__=='__main__':main()
