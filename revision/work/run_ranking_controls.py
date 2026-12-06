"""Fixed-explanation, family-fold XGBoost ranking stability sensitivity.

plan: validate inputs and freeze 270 panel references; pilot: first draw of
every regime/inventory (45 fit references); run: all draws (1350 references).
Identical marker panels reuse verified fold fits. No held-out test genotypes.
"""
import os
for n in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[n]='4'
import argparse
from collections import defaultdict
import csv
import hashlib
import itertools
import json
from pathlib import Path
import random
import time
import numpy as np
from brca_matched_markers import rows, sha, require, write_tsv, put_json

CLASSES=['AFR','AMR','EAS','EUR','SAS']


def stability(sets, universe):
    """Descriptive Jaccard and Nogueira estimator, allowing variable set sizes."""
    require(len(sets)==5 and universe>1,'Stability dimensions')
    frequencies=np.zeros(universe,dtype=float)
    for selected in sets:
        require(all(0<=i<universe for i in selected),'Selection outside universe')
        for i in selected:frequencies[i]+=1/5
    proportion=frequencies.mean()
    corrected=None
    if 0<proportion<1:
        corrected=float(1-(5/4)*np.mean(frequencies*(1-frequencies))/(proportion*(1-proportion)))
    pairs=[]
    for a,b in itertools.combinations(range(5),2):
        union=sets[a]|sets[b]
        # Two empty sets carry no ranking evidence; leave overlap undefined.
        pairs.append(len(sets[a]&sets[b])/len(union) if union else None)
    valid=[p for p in pairs if p is not None]
    return dict(mean_Jaccard=float(np.mean(valid)) if valid else None,
        Nogueira_stability=corrected,selected_min=min(map(len,sets)),selected_max=max(map(len,sets)),
        recurring_all_five=len(set.intersection(*sets)),selected_any_fold=len(set.union(*sets)),
        eligible_universe=universe)


def graph_groups(features, report):
    index={r['variant_ID']:i for i,r in enumerate(features)}
    parent=list(range(len(features)))
    def find(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]];i=parent[i]
        return i
    edges=0
    with report.open(newline='') as f:
        reader=csv.DictReader(f,delimiter='\t')
        require({'ID_A','ID_B','UNPHASED_R2'}<=set(reader.fieldnames),'LD report columns')
        for r in reader:
            require(r['ID_A'] in index and r['ID_B'] in index,'Unknown LD variant')
            require(float(r['UNPHASED_R2'])>=.8-1e-6,'LD report threshold')
            a,b=find(index[r['ID_A']]),find(index[r['ID_B']])
            if a!=b:parent[max(a,b)]=min(a,b)
            edges+=1
    # Group ID is the lexicographically first variant ID in the component.
    members=defaultdict(list)
    for i in range(len(features)):members[find(i)].append(i)
    names={root:min(features[i]['variant_ID'] for i in indices) for root,indices in members.items()}
    groups=[names[find(i)] for i in range(len(features))]
    return groups,dict(edges=edges,components=len(members),largest_component=max(map(len,members.values())),
        singleton_components=sum(len(v)==1 for v in members.values()))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project',required=True,type=Path)
    parser.add_argument('--analysis',required=True,type=Path)
    parser.add_argument('--stage',choices=['plan','pilot','run'],default='plan')
    args=parser.parse_args()
    project,base=args.project.resolve(),args.analysis.resolve()
    prep=base/'ranking_controls';out=prep/'stability'
    out.mkdir(exist_ok=True)
    require(project!=base and project not in base.parents,'Separate output directory required')
    complete=json.loads((prep/'PREPARATION_COMPLETE.json').read_text())
    require(complete['policy_sha256']==sha(prep/'policy.json'),'Preparation policy changed')
    for name,digest in complete['outputs_sha256'].items():require(sha(prep/name)==digest,'Preparation output changed')
    original=json.loads((base/'protocol.json').read_text())
    for name,digest in original['sources'].items():require(sha(project/name)==digest,'Original input changed: '+name)
    preparation=json.loads((prep/'policy.json').read_text())
    require(sha(prep/'explanation_panel.tsv')==preparation['explanation_panel_sha256'],'Explanation panel changed')
    require(sha(prep/'active_training_assignments.tsv')==preparation['active_assignments_sha256'],'Active samples changed')
    require(complete['LD_matched_quotas']=={'BRCA1':48,'BRCA2':24},'Review changed LD quotas')
    features=rows(project/'analysis/ML/genotypes/combined_flank1Mb_ALT.features.tsv')
    index={r['variant_ID']:i for i,r in enumerate(features)}
    require(len(features)==len(index)==20943,'Variant identities')
    pools={}
    for kind in ['gene','extended','flank_only']:
        ids=(prep/f'{kind}_eligible.txt').read_text().split()
        require(len(ids)==len(set(ids)),'Duplicate eligible IDs')
        pools[('unpruned',kind)]=sorted(index[v] for v in ids)
    kept=rows(prep/'common_LD_retained_variants.tsv')
    for kind in ['gene','extended','flank_only']:
        pools[('LD',kind)]=sorted(index[r['variant_ID']] for r in kept if r['inventory']==kind)
        require(set(pools[('LD',kind)])<=set(pools[('unpruned',kind)]),'LD pool not nested')
        # Confirm common representatives really occur in every fitting-fold list.
        for fold in range(1,6):
            kept_ids=set((prep/f'{kind}_fold{fold}.prune.in').read_text().split())
            require(all(features[i]['variant_ID'] in kept_ids for i in pools[('LD',kind)]),'LD representative absent in fitting fold')
    regimes=[('unpruned877','unpruned',{'BRCA1':579,'BRCA2':298}),
             ('unpruned72','unpruned',{'BRCA1':48,'BRCA2':24}),
             ('LD72','LD',{'BRCA1':48,'BRCA2':24})]
    panels=[]
    for regime_code,(regime,source,quota) in enumerate(regimes):
        for draw in range(1,31):
            for kind_code,kind in enumerate(['gene','extended','flank_only']):
                rng=random.Random(20261206+10000*regime_code+10*draw+kind_code)
                columns=[]
                for locus,n in quota.items():
                    pool=[i for i in pools[(source,kind)] if features[i]['gene_region']==locus]
                    require(len(pool)>=n,'Insufficient eligible variants')
                    columns.extend(rng.sample(pool,n))
                columns.sort()
                require(len(columns)==len(set(columns))==sum(quota.values()),'Panel size')
                signature=hashlib.sha256('\n'.join(features[i]['variant_ID'] for i in columns).encode()).hexdigest()
                panels.append(dict(panel_id=f'{regime}_{kind}_{draw:03d}',regime=regime,inventory=kind,draw=draw,
                                   columns=columns,signature=signature))
    group_names,graph_summary=graph_groups(features,prep/'reference_LD.vcor')
    write_tsv(out/'LD_reference_components.tsv',[dict(variant_ID=r['variant_ID'],LD_group=g) for r,g in zip(features,group_names)])
    write_tsv(out/'panel_variants.tsv',[dict(panel_id=p['panel_id'],regime=p['regime'],inventory=p['inventory'],draw=p['draw'],
        column=i,variant_ID=features[i]['variant_ID'],LD_group=group_names[i]) for p in panels for i in p['columns']])
    policy=dict(script_sha256=sha(Path(__file__)),helper_sha256=sha(Path(__file__).with_name('brca_matched_markers.py')),
        preparation_sha256=sha(prep/'PREPARATION_COMPLETE.json'),reserve_policy_sha256=sha(prep/'policy.json'),
        panel_seed=20261206,model_seed=20261009,regimes=[dict(name=r,source=s,quotas=q) for r,s,q in regimes],
        added_control='Unpruned72 added before stability fits, to compare LD selection and unpruned selection at the same candidate count. 877-versus72 comparisons change feature count and cannot isolate LD.',
        fixed_explanation='Same 100 class-balanced participants for all fits. Their full family groups excluded from fits and LD estimation. Original five validation-fold labels retained among remaining1865.',
        parameters=dict(max_depth=3,n_estimators=250,learning_rate=.05,subsample=1.,colsample_bytree=1.,reg_lambda=1.,
            objective='multi:softprob',num_class=5,eval_metric='mlogloss',tree_method='hist',device='cpu',n_jobs=4,random_state=20261009),
        SHAP='Exact native pred_contribs on raw class margins; global mean absolute contribution across fixed participants/classes; bias excluded. Model training-cover references vary between fits.',
        group_importance='For each fixed reference LD connected component represented in a panel, sum signed SHAP contributions over included members per participant/class, then average absolute grouped contributions. Incomplete component representation is explicit.',
        ranking='Top5,10,20,50 positive-importance features/groups where k<eligible universe; ties lexicographic. Report actual selection sizes; no zero-score padding.',
        statistics='Mean ten fold-pair Jaccards plus Nogueira variance-based chance correction, computed within each fixed candidate panel/group universe only. No independent-fold confidence intervals or hypothesis tests.',
        limitations='Fitting folds overlap. Eligibility/common-LD pools are intersections of fitting-fold-derived sets, defining a conditional descriptive universe, not nested predictive validation. Reference LD groups use pooled nonreserved development genotypes and may chain variants; they are not independent causal signals. Original full-cohort ascertainment, single cohort and fixed split remain.',
        sources={'explanation_panel.tsv':sha(prep/'explanation_panel.tsv'),'active_training_assignments.tsv':sha(prep/'active_training_assignments.tsv'),
                 'reserved_family_members.tsv':sha(prep/'reserved_family_members.tsv'),'reference_LD.vcor':sha(prep/'reference_LD.vcor')},
        panel_plan_sha256=sha(out/'panel_variants.tsv'),graph_summary=graph_summary)
    policy_path=out/'policy.json'
    if policy_path.exists():require(json.loads(policy_path.read_text())==policy,'Stability policy differs')
    else:put_json(policy_path,policy)
    print('PASS: 270 fixed panel references across three regimes; identical panels reuse audited fits.',flush=True)
    print('Reference LD components:',json.dumps(graph_summary),flush=True)
    if args.stage=='plan':
        print('PLAN COMPLETE. No models fitted.',flush=True);return
    from importlib.metadata import version
    import xgboost as xgb
    from sklearn.metrics import accuracy_score,f1_score
    from threadpoolctl import threadpool_limits
    environment=dict(packages={n:version(n) for n in ['numpy','scikit-learn','xgboost','threadpoolctl']})
    envpath=out/'environment.json'
    if envpath.exists():require(json.loads(envpath.read_text())==environment,'Environment changed')
    else:put_json(envpath,environment)
    if args.stage=='run':
        pilot=json.loads((out/'PILOT_PASSED.json').read_text())
        require(pilot['policy_sha256']==sha(policy_path),'Pilot policy changed')
    assignments=rows(project/'metadata/ML/splits/sample_split_assignments.tsv')
    lookup={r['IID']:r for r in assignments}
    active=rows(prep/'active_training_assignments.tsv');active_ids={r['IID'] for r in active}
    explain=rows(prep/'explanation_panel.tsv');explain_ids=[r['IID'] for r in explain]
    reserved=rows(prep/'reserved_family_members.tsv');reserved_groups={r['FAMILY_GROUP'] for r in reserved}
    require(len(active_ids)==1865 and len(explain_ids)==len(set(explain_ids))==100,'Development sample counts')
    require(set(explain_ids).isdisjoint(active_ids),'Explanation/fitting overlap')
    require(all(lookup[i]['PARTITION']=='train' for i in active_ids|set(explain_ids)),'Held-out inclusion')
    require({lookup[i]['FAMILY_GROUP'] for i in active_ids}.isdisjoint(reserved_groups),'Explanation family leakage')
    ids,matrix=[],[]
    with (project/'analysis/ML/genotypes/combined_flank1Mb_ALT.raw').open() as f:
        require(next(f).split()[6:]==[r['raw_column'] for r in features],'Genotype column order')
        seen=set()
        for line in f:
            fid,iid,_=line.split(None,2)
            require(iid in lookup and iid not in seen and fid==lookup[iid]['FID'],'Sample identity')
            seen.add(iid)
            if lookup[iid]['PARTITION']=='test':continue
            if iid not in active_ids and iid not in set(explain_ids):continue
            x=np.asarray(line.split()[6:],dtype=np.float32)
            require(len(x)==20943 and np.isfinite(x).all() and np.isin(x,[0,1,2]).all(),'Dosage validity')
            ids.append(iid);matrix.append(x)
    require(len(seen)==2503 and set(ids)==active_ids|set(explain_ids),'Genotype sample coverage')
    X=np.stack(matrix);del matrix
    row_index={iid:i for i,iid in enumerate(ids)}
    explanation_rows=np.array([row_index[i] for i in explain_ids])
    active_mask=np.array([i in active_ids for i in ids])
    folds=np.array([int(lookup[i]['TRAINING_VALIDATION_FOLD']) for i in ids])
    y=np.array([CLASSES.index(lookup[i]['SUPERPOP']) for i in ids])
    for pop in CLASSES:require(sum(r['SUPERPOP']==pop for r in explain)==20,'Explanation class balance')
    cache=out/'fits';cache.mkdir(exist_ok=True)
    selected_panels=[p for p in panels if args.stage=='run' or p['draw']==1]
    summary=[];fold_reports=[];ranking_rows=[]
    for p in selected_panels:
        columns=p['columns'];variant_ids=[features[i]['variant_ID'] for i in columns]
        represented_groups=sorted({group_names[i] for i in columns})
        group_index={g:j for j,g in enumerate(represented_groups)}
        group_codes=np.array([group_index[group_names[i]] for i in columns])
        scores=[];group_scores=[]
        for fold in range(1,6):
            prefix=cache/(p['signature']+f'_fold{fold}')
            done=Path(str(prefix)+'.complete.json');arrayfile=Path(str(prefix)+'.npz')
            reportfile=Path(str(prefix)+'.json');modelfile=Path(str(prefix)+'.ubj')
            if done.exists():
                saved=json.loads(done.read_text());require(saved['policy_sha256']==sha(policy_path),'Fit policy changed')
                for name,digest in saved['files'].items():require(sha(cache/name)==digest,'Fit checkpoint changed')
                with np.load(arrayfile,allow_pickle=False) as a:
                    require(a['variant_ID'].tolist()==variant_ids and a['explanation_IID'].tolist()==explain_ids,'Cached feature/explanation order')
                    score=a['global_importance'].copy();group_score=a['group_importance'].copy()
                    require(a['LD_group'].tolist()==represented_groups,'Cached group order')
                report=json.loads(reportfile.read_text())
                print('RESUME:',p['panel_id'],fold,flush=True)
            else:
                fit=active_mask & (folds!=fold);valid=active_mask & (folds==fold)
                require({lookup[i]['FAMILY_GROUP'] for i,k in zip(ids,fit) if k}.isdisjoint(
                    {lookup[i]['FAMILY_GROUP'] for i,k in zip(ids,valid) if k}),'Fitting/validation family leakage')
                require(set(y[fit])==set(y[valid])==set(range(5)),'Fitting/validation classes')
                data=X[:,columns]
                require((data[fit].max(axis=0)>data[fit].min(axis=0)).all(),'Panel has a fitting-constant feature')
                print('FITTING/SHAP:',p['panel_id'],f'fold{fold}/5',flush=True)
                start=time.monotonic();model=xgb.XGBClassifier(**policy['parameters'])
                with threadpool_limits(limits=4):
                    model.fit(data[fit],y[fit]);prob=model.predict_proba(data[valid])
                    require(np.array_equal(model.classes_,np.arange(5)),'Class order')
                    dm=xgb.DMatrix(data[explanation_rows],nthread=4);booster=model.get_booster()
                    phi=booster.predict(dm,pred_contribs=True,approx_contribs=False,strict_shape=True)
                    margin=booster.predict(dm,output_margin=True,strict_shape=True)
                    explained_probability=booster.predict(dm,strict_shape=True)
                require(phi.shape==(100,5,len(columns)+1) and np.isfinite(phi).all(),'TreeSHAP shape/finiteness')
                reconstructed=phi.astype(np.float64).sum(axis=2)
                require(np.allclose(reconstructed,margin,rtol=2e-5,atol=2e-4),'TreeSHAP margin additivity')
                exp=np.exp(reconstructed-reconstructed.max(axis=1,keepdims=True));softmax=exp/exp.sum(axis=1,keepdims=True)
                require(np.allclose(softmax,explained_probability,rtol=2e-5,atol=2e-5),'TreeSHAP probability reconstruction')
                contributions=phi[:,:,:-1].astype(np.float64)
                class_abs=np.abs(contributions).mean(axis=0)
                score=class_abs.mean(axis=0)
                grouped=np.zeros((100,5,len(represented_groups)))
                for j,g in enumerate(group_codes):grouped[:,:,g]+=contributions[:,:,j]
                group_score=np.abs(grouped).mean(axis=(0,1))
                require(np.allclose(grouped.sum(axis=2),contributions.sum(axis=2),atol=1e-10),'Grouped SHAP sum')
                require(prob.shape==(int(valid.sum()),5) and np.isfinite(prob).all()
                    and np.allclose(prob.sum(axis=1),1,atol=1e-5),'Validation probabilities')
                pred=prob.argmax(axis=1)
                report=dict(fold=fold,candidate_features=len(columns),fitting_samples=int(fit.sum()),
                    validation_samples=int(valid.sum()),explanation_samples=100,validation_accuracy=float(accuracy_score(y[valid],pred)),
                    validation_macro_F1=float(f1_score(y[valid],pred,average='macro',zero_division=0)),
                    maximum_additivity_error=float(np.abs(reconstructed-margin).max()),elapsed_seconds=round(time.monotonic()-start,2))
                np.savez_compressed(arrayfile,variant_ID=np.array(variant_ids),explanation_IID=np.array(explain_ids),
                    global_importance=score,mean_abs_SHAP_by_class=class_abs,group_importance=group_score,
                    LD_group=np.array(represented_groups),explanation_raw_margin=margin)
                booster.save_model(modelfile);put_json(reportfile,report)
                put_json(done,dict(policy_sha256=sha(policy_path),files={f.name:sha(f) for f in [arrayfile,reportfile,modelfile]}))
            require(score.shape==(len(columns),) and group_score.shape==(len(represented_groups),),'Importance dimensions')
            require(np.isfinite(score).all() and (score>=0).all() and np.isfinite(group_score).all() and (group_score>=0).all(),'Importance validity')
            scores.append(score);group_scores.append(group_score)
            fold_reports.append(dict(panel_id=p['panel_id'],regime=p['regime'],inventory=p['inventory'],draw=p['draw'],**report))
        for level,names,values in [('variant',variant_ids,np.stack(scores)),('LD_group',represented_groups,np.stack(group_scores))]:
            for k in [5,10,20,50]:
                if k>=len(names):continue
                sets=[]
                for fold in range(5):
                    ranked=sorted([i for i in range(len(names)) if values[fold,i]>0],key=lambda i:(-values[fold,i],names[i]))[:k]
                    sets.append(set(ranked))
                    ranking_rows.extend(dict(panel_id=p['panel_id'],regime=p['regime'],inventory=p['inventory'],draw=p['draw'],
                        level=level,top_k=k,fold=fold+1,rank=rank,identifier=names[i],importance=float(values[fold,i])) for rank,i in enumerate(ranked,1))
                summary.append(dict(panel_id=p['panel_id'],regime=p['regime'],inventory=p['inventory'],draw=p['draw'],
                    level=level,top_k=k,**stability(sets,len(names))))
        print('PANEL COMPLETE:',p['panel_id'],flush=True)
    tag='pilot' if args.stage=='pilot' else 'full'
    write_tsv(out/f'{tag}_stability.tsv',summary)
    write_tsv(out/f'{tag}_fold_metrics.tsv',fold_reports)
    write_tsv(out/f'{tag}_ranked_lists.tsv',ranking_rows)
    marker='PILOT_PASSED.json' if args.stage=='pilot' else 'STABILITY_COMPLETE.json'
    put_json(out/marker,dict(policy_sha256=sha(policy_path),panels=len(selected_panels),fit_references=len(fold_reports),
        unique_fit_checkpoints=len(list(cache.glob('*.complete.json'))),no_heldout_dosages_decoded=True,
        outputs={name:sha(out/name) for name in [f'{tag}_stability.tsv',f'{tag}_fold_metrics.tsv',f'{tag}_ranked_lists.tsv']}))
    print(f'{"RANKING PILOT PASSED" if args.stage=="pilot" else "RANKING RUN COMPLETE"}: {len(selected_panels)} panel references; {len(fold_reports)} fold-fit references. SHAP additivity and fixed explanation identities verified.',flush=True)


if __name__=='__main__':main()
