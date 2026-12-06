"""Repeated count/LD-controlled classification and fixed-explanation ranking.

plan freezes all panels; pilot uses repeat1/draw1 (63 fit references:45 inner
XGBoost and18 outer classifiers); run uses all10 repeats/5draws (3150 fit
references before exact-panel reuse). No hyperparameter retuning.
"""
import os
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='4'
import argparse
import hashlib
import json
from pathlib import Path
import random
import time
import warnings
import numpy as np
from brca_matched_markers import rows,sha,require,write_tsv,put_json
from prepare_repeated_controls import load_exports
from run_ranking_controls import graph_groups,stability

CLASSES=['AFR','AMR','EAS','EUR','SAS']


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--project',required=True,type=Path)
    ap.add_argument('--analysis',required=True,type=Path)
    ap.add_argument('--stage',choices=['plan','pilot','run'],default='plan')
    args=ap.parse_args();project,base=args.project.resolve(),args.analysis.resolve()
    require(project!=base and project not in base.parents,'Separate output directory required')
    prep=base/'repeated_controlled';out=prep/'models_and_rankings';out.mkdir(exist_ok=True)
    ready=json.loads((prep/'PREPARATION_COMPLETE.json').read_text())
    require(ready['policy_sha256']==sha(prep/'preparation_policy.json') and
        ready['counts_sha256']==sha(prep/'common_inventory_counts.tsv'),'Preparation changed')
    prep_policy=json.loads((prep/'preparation_policy.json').read_text())
    require(sha(prep/'all_assignments.tsv')==prep_policy['assignments_sha256'],'Assignments changed')
    require(sha(prep/'fixed_explanation_panel.tsv')==prep_policy['fixed_explanation_sha256'],'Explanation panel changed')
    require(sha(prep/'excluded_family_members.tsv')==prep_policy['excluded_families_sha256'],'Reserve changed')
    require(ready['quotas']=={'unpruned_large':{'BRCA1':529,'BRCA2':272},'small':{'BRCA1':38,'BRCA2':20}},'Review changed quotas')
    cohort=rows(project/'metadata/ML/splits/sample_split_assignments.tsv')
    require(sha(project/'metadata/ML/splits/sample_split_assignments.tsv')==prep_policy['original_split_sha256'],'Cohort changed')
    lookup={r['IID']:r for r in cohort};require(len(lookup)==len(cohort)==2503,'Cohort uniqueness')
    explanation=rows(prep/'fixed_explanation_panel.tsv');explain_ids=[r['IID'] for r in explanation]
    reserved=rows(prep/'excluded_family_members.tsv');reserved_groups={r['FAMILY_GROUP'] for r in reserved}
    require(len(explain_ids)==len(set(explain_ids))==100 and len(reserved)==137,'Reserve counts')
    require(all(sum(r['SUPERPOP']==c for r in explanation)==20 for c in CLASSES),'Explanation balance')
    feature_prep=base/'training_ascertainment'
    features=[]
    for locus in ['BRCA1','BRCA2']:
        require(sha(feature_prep/f'{locus}_export_complete.json')==prep_policy['export_manifests'][locus],'Export manifest changed')
        features.extend(rows(feature_prep/f'{locus}_features.tsv'))
    index={r['variant_ID']:i for i,r in enumerate(features)}
    require(len(features)==len(index)==99141,'Feature identities')
    regimes=[('unpruned_large','unpruned',ready['quotas']['unpruned_large']),
        ('unpruned_small','unpruned',ready['quotas']['small']),('LD_small','LD',ready['quotas']['small'])]
    all_panels=[];records={};group_maps={};graph_summaries=[];input_hashes={}
    for repeat in range(1,11):
        directory=prep/f'repeat{repeat:02d}'
        marker=json.loads((directory/'INPUTS_COMPLETE.json').read_text())
        require(marker['policy_sha256']==ready['policy_sha256'],'Repeat preparation policy')
        for name,digest in marker['files'].items():require(sha(directory/name)==digest,'Repeat input changed')
        record=rows(directory/'assignments.tsv');records[repeat]=record
        # Verify identical identity/order with both the global manifest and loader.
        global_record=[r for r in rows(prep/'all_assignments.tsv') if int(r['repeat'])==repeat]
        require(record==global_record and [r['IID'] for r in record]==[r['IID'] for r in cohort],'Allocation identity/order')
        require(all(r['PARTITION']=='reserve' for r in record if r['FAMILY_GROUP'] in reserved_groups),'Explanation family not reserved')
        require(sum(r['PARTITION']=='reserve' for r in record)==137,'Reserve coverage')
        common=rows(directory/'common_eligible_variants.tsv')
        common_ids={r['variant_ID'] for r in common}
        require(len(common)==len(common_ids) and common_ids<=index.keys(),'Common candidates')
        graph,gs=graph_groups(common,directory/'reference_LD.vcor')
        group_maps[repeat]={r['variant_ID']:g for r,g in zip(common,graph)}
        graph_summaries.append(dict(repeat=repeat,**gs))
        write_tsv(out/f'repeat{repeat:02d}_LD_components.tsv',[dict(variant_ID=r['variant_ID'],LD_group=g) for r,g in zip(common,graph)])
        kept=rows(directory/'common_LD_variants.tsv')
        pools={}
        for inventory in ['gene','extended','flank_only']:
            pools['unpruned',inventory]=sorted(index[r['variant_ID']] for r in common if inventory=='extended'
                or (int(r['within_gene_boundaries'])==1)==(inventory=='gene'))
            pools['LD',inventory]=sorted(index[r['variant_ID']] for r in kept if r['inventory']==inventory)
            require(len(pools['LD',inventory])==len(set(pools['LD',inventory]))
                and set(pools['LD',inventory])<=set(pools['unpruned',inventory]),'LD pool nesting')
        for regime_code,(regime,source,quota) in enumerate(regimes):
            for draw in range(1,6):
                for inventory_code,inventory in enumerate(['gene','extended','flank_only']):
                    seed=20261250+10000*repeat+1000*regime_code+10*draw+inventory_code
                    rng=random.Random(seed);columns=[]
                    for locus,n in quota.items():
                        pool=[i for i in pools[source,inventory] if features[i]['gene_region']==locus]
                        require(len(pool)>=n,'Quota exceeds pool');columns.extend(rng.sample(pool,n))
                    columns.sort();require(len(columns)==len(set(columns))==sum(quota.values()),'Panel count')
                    signature=hashlib.sha256('\n'.join(features[i]['variant_ID'] for i in columns).encode()).hexdigest()
                    all_panels.append(dict(panel_id=f'r{repeat:02d}_{regime}_{inventory}_{draw:02d}',repeat=repeat,
                        regime=regime,inventory=inventory,draw=draw,seed=seed,columns=columns,signature=signature))
        input_hashes[f'repeat{repeat:02d}/INPUTS_COMPLETE.json']=sha(directory/'INPUTS_COMPLETE.json')
    require(len(all_panels)==450,'Panel count')
    write_tsv(out/'panel_variants.tsv',[dict(panel_id=p['panel_id'],repeat=p['repeat'],regime=p['regime'],inventory=p['inventory'],
        draw=p['draw'],column=i,variant_ID=features[i]['variant_ID'],locus=features[i]['gene_region'],
        LD_group=group_maps[p['repeat']][features[i]['variant_ID']]) for p in all_panels for i in p['columns']])
    write_tsv(out/'LD_graph_summary.tsv',graph_summaries)
    policy=dict(script_sha256=sha(Path(__file__)),helpers={n:sha(Path(__file__).with_name(n)) for n in
        ['brca_matched_markers.py','prepare_repeated_controls.py','run_ranking_controls.py']},
        preparation_complete_sha256=sha(prep/'PREPARATION_COMPLETE.json'),inputs=input_hashes,
        quotas=ready['quotas'],panel_seed_rule='20261250+10000*repeat+1000*regime_code+10*draw+inventory_code',
        panel_plan_sha256=sha(out/'panel_variants.tsv'),
        panels=450,draws_per_inventory_regime_repeat=5,outer_repeats=10,
        classification='Both logistic C=.1 and XGBoost depth3/250trees/lr.05/seed20261009 fit on outer training participants; test predictions only for same allocation. Frozen settings, no retuning.',
        rankings='Five inner XGBoost refits per fixed candidate panel; same100 explanation participants for all repeats/fits; every member of their families excluded from fitting/test/LD. Fitting-only mean imputation and constant-feature removal; logistic fitting-only scaling.',
        SHAP='Exact raw-margin native contributions, class/participant mean absolute importance; bias excluded. Margin additivity and probability reconstruction verified. Training-cover references vary.',
        LD_group_SHAP='Within each reference component, sum signed contributions of included panel members per participant/class, then average absolute values. Components may contain unmodelled members, be linked by chains, and differ across allocations.',
        cutoffs='Fixed k5,10,20,50 if k<universe plus10%-of-universe floor with minimum1; positive importance only; record actual sizes, never pad zeros. Near-full top50of58 is a sensitivity result, not sufficient evidence of high stability.',
        inference='Jaccard and Nogueira descriptive stability within each fixed candidate/group universe. No list overlap between different panels or component identifiers across outer allocations. Summarise paired classification and stability contrasts within allocation first; repeats/panels/folds overlap and are not independent replications.',
        scope='Three regimes801 unpruned and58 unpruned/LD-pruned, all3 inventories,5 draws,10 allocations. Maximum2700 XGBoost fit references and450 additional outer logistic fits; identical panels reuse exact fitting checkpoints.',
        limitations='Conditional common eligibility from outer training and five inner fitting partitions; initial variant-type/cohort definition fixed. Pooled500kb LD pruning and reference1Mb r2>=.8 groups do not remove all LD or establish causal signals. Fixed originally developed hyperparameters; not external validation or fully nested tuning.')
    policy_path=out/'policy.json'
    if policy_path.exists():require(json.loads(policy_path.read_text())==policy,'Model/ranking policy differs')
    else:put_json(policy_path,policy)
    print('PASS:450 panel references frozen; common quotas801/58/58 across10 controlled allocations.',flush=True)
    print('PASS: fixed explanation families are outside every fitting, validation and test set.',flush=True)
    if args.stage=='plan':
        print('REPEATED CONTROLLED MODEL PLAN COMPLETE. No model fits executed.',flush=True);return
    if args.stage=='run':
        require(json.loads((out/'PILOT_PASSED.json').read_text())['policy_sha256']==sha(policy_path),'Pilot required')
    loaded_features,X=load_exports(feature_prep,cohort)
    require(loaded_features==features,'Feature metadata/order changed')
    from importlib.metadata import version
    import xgboost as xgb
    import joblib
    from sklearn.impute import SimpleImputer
    from sklearn.feature_selection import VarianceThreshold
    from sklearn.preprocessing import StandardScaler
    from sklearn.pipeline import make_pipeline
    from sklearn.linear_model import LogisticRegression
    from sklearn.exceptions import ConvergenceWarning
    from sklearn.metrics import accuracy_score,f1_score
    from threadpoolctl import threadpool_limits
    environment=dict(packages={n:version(n) for n in ['numpy','scikit-learn','xgboost','joblib']})
    envpath=out/'environment.json'
    if envpath.exists():require(json.loads(envpath.read_text())==environment,'Environment changed')
    else:put_json(envpath,environment)
    sample_index={r['IID']:i for i,r in enumerate(cohort)}
    explain_rows=np.array([sample_index[i] for i in explain_ids]);y=np.array([CLASSES.index(r['SUPERPOP']) for r in cohort])
    selected=[p for p in all_panels if args.stage=='run' or (p['repeat']==1 and p['draw']==1)]
    summaries=[];rank_rows=[];fit_reports=[];skipped=[]
    for p in selected:
        repeat=p['repeat'];record=records[repeat];columns=p['columns'];variant_ids=[features[i]['variant_ID'] for i in columns]
        group_map=group_maps[repeat];groups=sorted({group_map[v] for v in variant_ids});group_index={g:i for i,g in enumerate(groups)}
        group_codes=np.array([group_index[group_map[v]] for v in variant_ids])
        training=np.array([r['PARTITION']=='train' for r in record]);test=np.array([r['PARTITION']=='test' for r in record])
        folds=np.array([int(r['VALIDATION_FOLD']) if r['PARTITION']=='train' else 0 for r in record])
        data=X[:,columns].astype(np.float32);data[data==255]=np.nan
        scores=[];group_scores=[]
        cache=out/f'repeat{repeat:02d}_fits';cache.mkdir(exist_ok=True)
        for partition in ['fold1','fold2','fold3','fold4','fold5','outer']:
            fit=training if partition=='outer' else training&(folds!=int(partition[-1]))
            evaluation=test if partition=='outer' else training&(folds==int(partition[-1]))
            require(set(y[fit])==set(y[evaluation])==set(range(5)),'Class coverage')
            fitting_groups={r['FAMILY_GROUP'] for r,k in zip(record,fit) if k}
            require(fitting_groups.isdisjoint(reserved_groups),'Explanation family in fit')
            require(fitting_groups.isdisjoint(r['FAMILY_GROUP'] for r,k in zip(record,evaluation) if k),'Evaluation family leakage')
            require(not fit[explain_rows].any() and not evaluation[explain_rows].any(),'Explanation overlap')
            for family in (['xgboost','logistic'] if partition=='outer' else ['xgboost']):
                prefix=cache/(p['signature']+'_'+partition+'_'+family)
                done=Path(str(prefix)+'.complete.json');modelpath=Path(str(prefix)+'.joblib')
                reportpath=Path(str(prefix)+'.json');predpath=Path(str(prefix)+'_predictions.tsv');arraypath=Path(str(prefix)+'.npz')
                if done.exists():
                    saved=json.loads(done.read_text());require(saved['policy_sha256']==sha(policy_path),'Fit policy changed')
                    for name,digest in saved['files'].items():require(sha(cache/name)==digest,'Fit artifact changed')
                    report=json.loads(reportpath.read_text())
                    if partition!='outer':
                        with np.load(arraypath,allow_pickle=False) as a:
                            require(a['variant_ID'].tolist()==variant_ids and a['explanation_IID'].tolist()==explain_ids
                                and a['LD_group'].tolist()==groups,'SHAP checkpoint identity')
                            score=a['global_importance'].copy();group_score=a['group_importance'].copy()
                    print('RESUME:',p['panel_id'],partition,family,flush=True)
                else:
                    print('FITTING:',p['panel_id'],partition,family,flush=True);start=time.monotonic()
                    if family=='logistic':
                        model=make_pipeline(SimpleImputer(strategy='mean'),VarianceThreshold(),StandardScaler(),
                            LogisticRegression(C=.1,solver='lbfgs',max_iter=3000,tol=1e-4))
                    else:
                        model=make_pipeline(SimpleImputer(strategy='mean'),VarianceThreshold(),xgb.XGBClassifier(
                            max_depth=3,n_estimators=250,learning_rate=.05,subsample=1.,colsample_bytree=1.,reg_lambda=1.,
                            objective='multi:softprob',num_class=5,eval_metric='mlogloss',tree_method='hist',device='cpu',n_jobs=4,random_state=20261009))
                    with warnings.catch_warnings(),threadpool_limits(limits=4):
                        warnings.simplefilter('error',ConvergenceWarning)
                        model.fit(data[fit],y[fit]);prob=model.predict_proba(data[evaluation])
                    require(np.array_equal(model.classes_,np.arange(5)) and prob.shape==(int(evaluation.sum()),5)
                        and np.isfinite(prob).all() and np.allclose(prob.sum(axis=1),1,atol=1e-5),'Evaluation probabilities')
                    require(np.isfinite(model[0].statistics_).all(),'Fitting-only imputation statistics')
                    pred=prob.argmax(axis=1)
                    report=dict(repeat=repeat,partition=partition,model=family,candidate_features=len(columns),
                        retained_features=int(model[1].get_support().sum()),fitting_samples=int(fit.sum()),evaluation_samples=int(evaluation.sum()),
                        accuracy=float(accuracy_score(y[evaluation],pred)),macro_F1=float(f1_score(y[evaluation],pred,average='macro',zero_division=0)))
                    if partition!='outer':
                        transformed=model[1].transform(model[0].transform(data[explain_rows]))
                        booster=model[-1].get_booster();dm=xgb.DMatrix(transformed,nthread=4)
                        with threadpool_limits(limits=4):
                            phi=booster.predict(dm,pred_contribs=True,approx_contribs=False,strict_shape=True)
                            margin=booster.predict(dm,output_margin=True,strict_shape=True)
                            probability=booster.predict(dm,strict_shape=True)
                        require(phi.shape==(100,5,transformed.shape[1]+1) and np.isfinite(phi).all(),'SHAP shape/finiteness')
                        reconstructed=phi.astype(np.float64).sum(axis=2)
                        require(np.allclose(reconstructed,margin,rtol=2e-5,atol=2e-4),'SHAP additivity')
                        exp=np.exp(reconstructed-reconstructed.max(axis=1,keepdims=True));softmax=exp/exp.sum(axis=1,keepdims=True)
                        require(np.allclose(softmax,probability,rtol=2e-5,atol=2e-5),'SHAP probability reconstruction')
                        contributions=np.zeros((100,5,len(columns)));support=model[1].get_support()
                        contributions[:,:,support]=phi[:,:,:-1]
                        class_abs=np.abs(contributions).mean(axis=0);score=class_abs.mean(axis=0)
                        grouped=np.zeros((100,5,len(groups)))
                        for i,g in enumerate(group_codes):grouped[:,:,g]+=contributions[:,:,i]
                        require(np.allclose(grouped.sum(axis=2),contributions.sum(axis=2),rtol=1e-8,atol=1e-10),'Grouped contribution sum')
                        group_score=np.abs(grouped).mean(axis=(0,1))
                        np.savez_compressed(arraypath,variant_ID=np.array(variant_ids),explanation_IID=np.array(explain_ids),
                            LD_group=np.array(groups),global_importance=score,mean_abs_SHAP_by_class=class_abs,
                            group_importance=group_score,explanation_raw_margin=margin)
                        report['maximum_additivity_error']=float(np.abs(reconstructed-margin).max())
                    report['elapsed_seconds']=round(time.monotonic()-start,2)
                    eval_indices=np.flatnonzero(evaluation)
                    write_tsv(predpath,[dict(IID=cohort[i]['IID'],FAMILY_GROUP=cohort[i]['FAMILY_GROUP'],true_label=CLASSES[y[i]],
                        predicted_label=CLASSES[int(pred[j])],**{'prob_'+c:float(prob[j,k]) for k,c in enumerate(CLASSES)}) for j,i in enumerate(eval_indices)])
                    joblib.dump(dict(model=model,variant_ID=variant_ids,fitting_IID=[cohort[i]['IID'] for i in np.flatnonzero(fit)],
                        evaluation_IID=[cohort[i]['IID'] for i in eval_indices]),modelpath,compress=3)
                    put_json(reportpath,report)
                    files=[modelpath,reportpath,predpath]+([arraypath] if partition!='outer' else [])
                    put_json(done,dict(policy_sha256=sha(policy_path),files={f.name:sha(f) for f in files}))
                fit_reports.append(dict(panel_id=p['panel_id'],regime=p['regime'],inventory=p['inventory'],draw=p['draw'],signature=p['signature'],**report))
                if partition!='outer':
                    require(score.shape==(len(columns),) and group_score.shape==(len(groups),),'Importance dimensions')
                    require(np.isfinite(score).all() and (score>=0).all() and np.isfinite(group_score).all() and (group_score>=0).all(),'Importance validity')
                    scores.append(score);group_scores.append(group_score)
        require(len(scores)==len(group_scores)==5,'Ranking fold count')
        for level,names,values in [('variant',variant_ids,np.stack(scores)),('LD_group',groups,np.stack(group_scores))]:
            cutoffs=[('top'+str(k),k) for k in [5,10,20,50]]+[('fraction10pct',max(1,int(.1*len(names))))]
            for label,k in cutoffs:
                if k>=len(names):
                    skipped.append(dict(panel_id=p['panel_id'],level=level,cutoff=label,top_k=k,universe=len(names)));continue
                selected_sets=[]
                for fold in range(5):
                    ranked=sorted((i for i,v in enumerate(values[fold]) if v>0),key=lambda i:(-values[fold,i],names[i]))[:k]
                    selected_sets.append(set(ranked))
                    rank_rows.extend(dict(panel_id=p['panel_id'],repeat=repeat,regime=p['regime'],inventory=p['inventory'],draw=p['draw'],
                        level=level,cutoff=label,top_k=k,fold=fold+1,rank=rank,identifier=names[i],importance=float(values[fold,i])) for rank,i in enumerate(ranked,1))
                summaries.append(dict(panel_id=p['panel_id'],repeat=repeat,regime=p['regime'],inventory=p['inventory'],draw=p['draw'],
                    level=level,cutoff=label,top_k=k,**stability(selected_sets,len(names))))
        print('CONTROLLED PANEL COMPLETE:',p['panel_id'],flush=True)
    expected=63 if args.stage=='pilot' else 3150
    require(len(fit_reports)==expected and len(selected)==(9 if args.stage=='pilot' else 450),'Fit reference count')
    tag='pilot' if args.stage=='pilot' else 'full'
    write_tsv(out/f'{tag}_fit_metrics.tsv',fit_reports);write_tsv(out/f'{tag}_stability.tsv',summaries)
    write_tsv(out/f'{tag}_ranked_lists.tsv',rank_rows)
    if skipped:write_tsv(out/f'{tag}_infeasible_cutoffs.tsv',skipped)
    outputs=[f'{tag}_fit_metrics.tsv',f'{tag}_stability.tsv',f'{tag}_ranked_lists.tsv']
    if skipped:outputs.append(f'{tag}_infeasible_cutoffs.tsv')
    put_json(out/('PILOT_PASSED.json' if args.stage=='pilot' else 'REPEATED_CONTROLS_COMPLETE.json'),
        dict(policy_sha256=sha(policy_path),panels=len(selected),fit_references=len(fit_reports),
             outputs={n:sha(out/n) for n in outputs},fixed_explanation_participants=100))
    print(f'{"REPEATED CONTROLLED PILOT PASSED" if args.stage=="pilot" else "REPEATED CONTROLLED RUN COMPLETE"}: {len(selected)} panels; {len(fit_reports)} fit references. Paired uncertainty and descriptive cross-repeat summaries follow.',flush=True)


if __name__=='__main__':main()
