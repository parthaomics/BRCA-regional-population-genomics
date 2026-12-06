"""Audit controlled repeats, bootstrap within allocations, summarise descriptively.

Classification contrasts are paired over test families within each allocation.
Panel means are computed within allocation before cross-allocation summaries.
No independent-fold/panel/repeat confidence intervals or tests are calculated.
"""
import os
for name in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[name]='4'
import argparse
from collections import defaultdict
import hashlib
import itertools
import json
from pathlib import Path
import statistics
import numpy as np
from brca_matched_markers import rows,sha,require,write_tsv,put_json
from bootstrap_matched_markers import measures

CLASSES=['AFR','AMR','EAS','EUR','SAS']


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--analysis',required=True,type=Path)
    args=ap.parse_args();prep=args.analysis.resolve()/'repeated_controlled';root=prep/'models_and_rankings'
    out=root/'verification';out.mkdir(exist_ok=True)
    complete=json.loads((root/'REPEATED_CONTROLS_COMPLETE.json').read_text())
    require(complete['panels']==450 and complete['fit_references']==3150,'Completion count')
    require(complete['policy_sha256']==sha(root/'policy.json'),'Run policy changed')
    for name,digest in complete['outputs'].items():require(sha(root/name)==digest,'Run output changed')
    policy=json.loads((root/'policy.json').read_text())
    require(policy['panel_plan_sha256']==sha(root/'panel_variants.tsv'),'Panel plan changed')
    ready=json.loads((prep/'PREPARATION_COMPLETE.json').read_text())
    require(sha(prep/'PREPARATION_COMPLETE.json')==policy['preparation_complete_sha256'],'Preparation changed')
    prep_policy=json.loads((prep/'preparation_policy.json').read_text())
    require(sha(prep/'all_assignments.tsv')==prep_policy['assignments_sha256'],'Assignments changed')
    explanation=rows(prep/'fixed_explanation_panel.tsv');explain_ids=[r['IID'] for r in explanation]
    reserved=rows(prep/'excluded_family_members.tsv');reserved_groups={r['FAMILY_GROUP'] for r in reserved}
    require(len(explain_ids)==len(set(explain_ids))==100 and len(reserved)==137,'Reserved explanation count')
    require(sha(prep/'fixed_explanation_panel.tsv')==prep_policy['fixed_explanation_sha256'],'Explanation changed')
    assignments=defaultdict(dict)
    for r in rows(prep/'all_assignments.tsv'):
        repeat=int(r['repeat']);require(r['IID'] not in assignments[repeat],'Duplicate assignment')
        assignments[repeat][r['IID']]=r
    require(set(assignments)==set(range(1,11)),'Allocation count')
    for repeat,lookup in assignments.items():
        require(len(lookup)==2503,'Cohort coverage')
        families=defaultdict(set)
        for r in lookup.values():families[r['FAMILY_GROUP']].add(r['PARTITION'])
        require(all(len(v)==1 for v in families.values()),'Family crosses outer boundary')
        require(all(r['PARTITION']=='reserve' for r in lookup.values() if r['FAMILY_GROUP'] in reserved_groups),'Reserve leakage')
        require(sum(r['PARTITION']=='reserve' for r in lookup.values())==137,'Reserve size')
        for fold in range(1,6):
            fit={r['FAMILY_GROUP'] for r in lookup.values() if r['PARTITION']=='train' and int(r['VALIDATION_FOLD'])!=fold}
            valid={r['FAMILY_GROUP'] for r in lookup.values() if r['PARTITION']=='train' and int(r['VALIDATION_FOLD'])==fold}
            require(fit.isdisjoint(valid|reserved_groups),'Inner family leakage')
    plans=defaultdict(list)
    for r in rows(root/'panel_variants.tsv'):plans[r['panel_id']].append(r)
    require(len(plans)==450,'Panel plan count')
    signatures={}
    for pid,rs in plans.items():
        signature=hashlib.sha256('\n'.join(r['variant_ID'] for r in rs).encode()).hexdigest();signatures[pid]=signature
        quota=ready['quotas']['unpruned_large' if rs[0]['regime']=='unpruned_large' else 'small']
        require(len(rs)==len({r['variant_ID'] for r in rs})==sum(quota.values()),'Panel uniqueness/count')
        require(all(sum(r['locus']==l for r in rs)==n for l,n in quota.items()),'Locus quotas')
    metrics=rows(root/'full_fit_metrics.tsv')
    require(len(metrics)==3150 and len({(r['panel_id'],r['partition'],r['model']) for r in metrics})==3150,'Fit references')
    cached={};outer=[];prediction_hashes={};array_data={}
    for r in metrics:
        repeat=int(r['repeat']);pid=r['panel_id'];require(r['signature']==signatures[pid],'Panel signature')
        key=(repeat,r['signature'],r['partition'],r['model'])
        directory=root/f'repeat{repeat:02d}_fits';prefix=r['signature']+'_'+r['partition']+'_'+r['model']
        if key not in cached:
            marker=json.loads((directory/(prefix+'.complete.json')).read_text())
            require(marker['policy_sha256']==complete['policy_sha256'],'Fit policy changed')
            for name,digest in marker['files'].items():require(sha(directory/name)==digest,'Fit file changed: '+name)
            report=json.loads((directory/(prefix+'.json')).read_text())
            prediction_file=directory/(prefix+'_predictions.tsv');predictions=rows(prediction_file)
            lookup=assignments[repeat]
            if r['partition']=='outer':expected={i for i,s in lookup.items() if s['PARTITION']=='test'}
            else:expected={i for i,s in lookup.items() if s['PARTITION']=='train' and s['VALIDATION_FOLD']==r['partition'][-1]}
            require(len(predictions)==len(expected) and {p['IID'] for p in predictions}==expected,'Evaluation sample set')
            require(len(expected)==int(r['evaluation_samples']),'Evaluation count')
            if r['partition']=='outer':fitting={i for i,s in lookup.items() if s['PARTITION']=='train'}
            else:fitting={i for i,s in lookup.items() if s['PARTITION']=='train' and s['VALIDATION_FOLD']!=r['partition'][-1]}
            require(len(fitting)==int(r['fitting_samples']) and fitting.isdisjoint(expected|set(explain_ids)),'Fitting sample count/overlap')
            groups=sorted({lookup[i]['FAMILY_GROUP'] for i in expected});group_index={g:i for i,g in enumerate(groups)}
            group_cm=np.zeros((len(groups),5,5))
            for p in predictions:
                s=lookup[p['IID']]
                require(p['FAMILY_GROUP']==s['FAMILY_GROUP'] and p['true_label']==s['SUPERPOP'],'Prediction metadata')
                probabilities=np.array([float(p['prob_'+c]) for c in CLASSES])
                require(np.isfinite(probabilities).all() and (probabilities>=0).all() and (probabilities<=1).all()
                    and abs(probabilities.sum()-1)<1e-5 and CLASSES[int(probabilities.argmax())]==p['predicted_label'],'Prediction probabilities')
                group_cm[group_index[s['FAMILY_GROUP']],CLASSES.index(p['true_label']),CLASSES.index(p['predicted_label'])]+=1
            point=measures(group_cm.sum(axis=0))
            require(abs(point[0]-float(r['accuracy']))<1e-12 and abs(point[1]-float(r['macro_F1']))<1e-12,'Metrics do not reproduce')
            cached[key]=(report,groups,group_cm,point)
            prediction_hashes[f'repeat{repeat:02d}/'+prediction_file.name]=sha(prediction_file)
            if r['partition']!='outer':
                with np.load(directory/(prefix+'.npz'),allow_pickle=False) as a:
                    require(a['variant_ID'].tolist()==[v['variant_ID'] for v in plans[pid]],'SHAP feature identity')
                    require(a['explanation_IID'].tolist()==explain_ids,'Fixed explanation identity')
                    require(a['LD_group'].tolist()==sorted({v['LD_group'] for v in plans[pid]}),'SHAP group identity')
                    require(np.allclose(a['global_importance'],a['mean_abs_SHAP_by_class'].mean(axis=0),rtol=0,atol=1e-14),'Global SHAP average')
                    array_data[key]={'variant':(a['variant_ID'].tolist(),a['global_importance'].copy()),
                                     'LD_group':(a['LD_group'].tolist(),a['group_importance'].copy())}
            if len(cached)%300==0:print('VERIFIED UNIQUE FITS:',len(cached),flush=True)
        report,groups,group_cm,point=cached[key]
        require(all(str(report[k])==r[k] for k in report),'Report/table discrepancy')
        require(int(r['candidate_features'])==len(plans[pid]),'Candidate count')
        if r['partition']=='outer':outer.append((r,groups,group_cm,point))
    require(len(outer)==900,'Outer classifier count')
    actual_checkpoints=sum(len(list((root/f'repeat{repeat:02d}_fits').glob('*.complete.json'))) for repeat in range(1,11))
    require(actual_checkpoints==len(cached),'Unexpected unreferenced checkpoint')
    print('PASS: all fit hashes, prediction metadata and metrics verified.',flush=True)
    # Independently reconstruct every reported ranking and chance correction.
    ranked=defaultdict(list)
    for r in rows(root/'full_ranked_lists.tsv'):
        ranked[r['panel_id'],r['level'],r['cutoff'],int(r['fold'])].append(r)
    stability_rows=rows(root/'full_stability.tsv')
    for r in stability_rows:
        pid=r['panel_id'];repeat=int(r['repeat']);k=int(r['top_k']);sets=[]
        for fold in range(1,6):
            key=(repeat,signatures[pid],f'fold{fold}','xgboost')
            names,values=array_data[key][r['level']]
            expected=sorted((i for i,v in enumerate(values) if v>0),key=lambda i:(-values[i],names[i]))[:k]
            saved=ranked[pid,r['level'],r['cutoff'],fold]
            require([int(s['rank']) for s in saved]==list(range(1,len(expected)+1)),'Rank index')
            require([s['identifier'] for s in saved]==[names[i] for i in expected],'Rank identities/ties')
            require(all(abs(float(s['importance'])-values[i])<1e-12 for s,i in zip(saved,expected)),'Rank importance')
            sets.append(set(names[i] for i in expected))
        require(len(names)==int(r['eligible_universe']),'Ranking universe')
        jac=[len(a&b)/len(a|b) for a,b in itertools.combinations(sets,2) if a|b]
        require((not jac and r['mean_Jaccard']=='') or (jac and abs(statistics.mean(jac)-float(r['mean_Jaccard']))<1e-12),'Jaccard mismatch')
        Z=np.array([[name in s for name in names] for s in sets],dtype=float);p=Z.mean()
        if 0<p<1:require(abs(1-Z.var(axis=0,ddof=1).mean()/(p*(1-p))-float(r['Nogueira_stability']))<1e-12,'Chance-corrected stability mismatch')
        else:require(r['Nogueira_stability']=='','Degenerate chance correction')
        require(int(r['selected_min'])==min(map(len,sets)) and int(r['selected_max'])==max(map(len,sets)),'Actual selected sizes')
        require(int(r['recurring_all_five'])==len(set.intersection(*sets)) and int(r['selected_any_fold'])==len(set.union(*sets)),'Recurrence')
    print('PASS: all ranked lists and stability statistics independently reconstructed.',flush=True)
    # Outer test family bootstrap: shared resampling across all90 classifier
    # references within each allocation, with the five panel draws held fixed.
    means=[];classification_contrasts=[];single_panel_spread=[]
    for repeat in range(1,11):
        lookup=assignments[repeat];selected_outer=[item for item in outer if int(item[0]['repeat'])==repeat]
        groups=selected_outer[0][1];index={g:i for i,g in enumerate(groups)};group_pop={}
        for s in lookup.values():
            if s['PARTITION']=='test':
                g,pop=s['FAMILY_GROUP'],s['SUPERPOP'];require(g not in group_pop or group_pop[g]==pop,'Family stratum')
                group_pop[g]=pop
        rng=np.random.default_rng(20261260+repeat);weights=np.zeros((10000,len(groups)),dtype=np.int32)
        for pop in CLASSES:
            ix=np.array([index[g] for g in groups if group_pop[g]==pop])
            require(len(ix)>0,'Absent bootstrap stratum')
            weights[:,ix]=rng.multinomial(len(ix),np.ones(len(ix))/len(ix),size=10000)
            require((weights[:,ix].sum(axis=1)==len(ix)).all(),'Stratum resampling')
        cells=defaultdict(list)
        for r,model_groups,cm,point in selected_outer:
            require(model_groups==groups,'Paired bootstrap group order')
            cells[r['regime'],r['inventory'],r['model']].append((cm,point))
        cell_dist={};cell_point={};saved_distributions={}
        for key,items in cells.items():
            require(len(items)==5,'Five marker draws required')
            values=np.stack([point for cm,point in items])
            distributions=[]
            for cm,point in items:
                simulated=(weights.astype(float)@cm.reshape(len(groups),25)).reshape(10000,5,5)
                distributions.append(measures(simulated))
            cell_dist[key]=np.mean(distributions,axis=0);cell_point[key]=values.mean(axis=0)
            saved_distributions['__'.join(key)]=cell_dist[key]
            for j,metric in enumerate(['accuracy','macro_F1']):
                means.append(dict(repeat=repeat,regime=key[0],inventory=key[1],model=key[2],metric=metric,
                    mean=float(values[:,j].mean()),panels=5))
                single_panel_spread.append(dict(repeat=repeat,regime=key[0],inventory=key[1],model=key[2],metric=metric,
                    SD=float(values[:,j].std(ddof=1)),minimum=float(values[:,j].min()),maximum=float(values[:,j].max())))
        for regime in ['unpruned_large','unpruned_small','LD_small']:
            for model in ['logistic','xgboost']:
                for inventory in ['extended','flank_only']:
                    key=(regime,inventory,model);gene=(regime,'gene',model)
                    point=cell_point[key]-cell_point[gene];dist=cell_dist[key]-cell_dist[gene]
                    for j,metric in enumerate(['accuracy','macro_F1']):
                        lo,hi=np.quantile(dist[:,j],[.025,.975],method='linear')
                        classification_contrasts.append(dict(repeat=repeat,regime=regime,inventory=inventory,model=model,
                            metric=metric,difference=float(point[j]),CI95_lower=float(lo),CI95_upper=float(hi)))
        np.savez_compressed(out/f'repeat{repeat:02d}_bootstrap.npz',family_group_weights=weights,
            family_group_ids=np.array(groups),**saved_distributions)
        print('PAIRED BOOTSTRAP COMPLETE: repeat',repeat,flush=True)
    def aggregate(records,keys,field):
        grouped=defaultdict(list)
        for r in records:
            if r[field] is not None:grouped[tuple(r[k] for k in keys)].append(r[field])
        result=[]
        for key,values in grouped.items():
            d=dict(zip(keys,key));d.update(repeats=len(values),mean=statistics.mean(values),
                SD=statistics.stdev(values) if len(values)>1 else None,minimum=min(values),maximum=max(values))
            if field=='difference':d.update(repeats_positive=sum(v>1e-12 for v in values),repeats_negative=sum(v< -1e-12 for v in values))
            result.append(d)
        return result
    performance=aggregate(means,['regime','inventory','model','metric'],'mean')
    differences=aggregate(classification_contrasts,['regime','inventory','model','metric'],'difference')
    # Descriptive within-allocation ranking means, then paired contrasts. Never
    # compare variant IDs from different candidate panels or allocations.
    cells=defaultdict(list)
    for r in stability_rows:cells[int(r['repeat']),r['regime'],r['inventory'],r['level'],r['cutoff']].append(r)
    rank_means=[];rank_lookup={}
    for (repeat,regime,inventory,level,cutoff),rs in cells.items():
        for metric in ['mean_Jaccard','Nogueira_stability']:
            values=[float(r[metric]) for r in rs if r[metric]!='']
            value=statistics.mean(values) if len(rs)==len(values)==5 else None
            row=dict(repeat=repeat,regime=regime,inventory=inventory,level=level,cutoff=cutoff,metric=metric,
                mean=value,eligible_panels=len(rs),defined_panels=len(values))
            rank_means.append(row);rank_lookup[repeat,regime,inventory,level,cutoff,metric]=value
    rank_differences=[]
    for r in rank_means:
        if r['inventory']=='gene' or r['mean'] is None:continue
        gene=rank_lookup.get((r['repeat'],r['regime'],'gene',r['level'],r['cutoff'],r['metric']))
        if gene is not None:rank_differences.append({k:r[k] for k in ['repeat','regime','inventory','level','cutoff','metric']}
            |dict(difference=r['mean']-gene))
    rank_summary=aggregate(rank_means,['regime','inventory','level','cutoff','metric'],'mean')
    rank_contrasts=aggregate(rank_differences,['regime','inventory','level','cutoff','metric'],'difference')
    tables={'classification_repeat_means.tsv':means,'classification_summary.tsv':performance,
        'classification_paired_CIs.tsv':classification_contrasts,'classification_difference_summary.tsv':differences,
        'marker_panel_spread.tsv':single_panel_spread,'ranking_repeat_means.tsv':rank_means,
        'ranking_summary.tsv':rank_summary,'ranking_repeat_differences.tsv':rank_differences,
        'ranking_difference_summary.tsv':rank_contrasts}
    for name,data in tables.items():write_tsv(out/name,data)
    verification=dict(verified_panel_references=450,verified_fit_references=3150,verified_unique_fits=len(cached),
        verified_stability_rows=len(stability_rows),fixed_explanation=100,globally_excluded_family_members=137,
        outer_classifier_references=900,conditional_bootstrap_replicates_per_allocation=10000,
        seed_rule='20261260+repeat',classification_paired_intervals=len(classification_contrasts),
        method='Average five marker-panel metrics within each allocation, then summarise ten allocation means. Bootstrap test families within allocation with identical weights for all panels/models; panel draws held fixed.',
        limitations='Cross-repeat SD/ranges are descriptive, not CIs from independent replications. Five inner fitting sets overlap. No independent-fold stability tests. Group-level comparisons requiring infeasible cutoffs or fewer than five defined panel estimates are omitted rather than treated as zero.',
        script_sha256=sha(Path(__file__)),analysis_policy_sha256=complete['policy_sha256'],numpy_version=np.__version__,
        prediction_sha256=prediction_hashes,outputs_sha256={name:sha(out/name) for name in tables})
    put_json(out/'VERIFICATION.json',verification)
    print('ALL VERIFICATION AND CONDITIONAL UNCERTAINTY CHECKS COMPLETE.',flush=True)
    print('ACCURACY SUMMARY:',json.dumps([r for r in performance if r['metric']=='accuracy'],indent=2))
    print('TOP10 VARIANT CHANCE CORRECTION:',json.dumps([r for r in rank_summary
        if r['level']=='variant' and r['cutoff']=='top10' and r['metric']=='Nogueira_stability'],indent=2))


if __name__=='__main__':main()
