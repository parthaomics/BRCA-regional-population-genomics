"""Audit 72 fitting-only-filtering fits and bootstrap paired heldout contrasts."""
import os
for name in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[name]='4'
import argparse
from collections import defaultdict
import json
from pathlib import Path
import numpy as np
from bootstrap_matched_markers import CLASSES,METRICS,read,sha,write,require,measures


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--project',required=True,type=Path)
    ap.add_argument('--analysis',required=True,type=Path)
    args=ap.parse_args();project=args.project;root=args.analysis/'training_ascertainment/sensitivity'
    out=root/'verification_bootstrap';out.mkdir(exist_ok=True)
    complete=json.loads((root/'ASCERTAINMENT_COMPLETE.json').read_text())
    require(complete['fit_references']==72 and complete['policy_sha256']==sha(root/'policy.json')
            and complete['metrics_sha256']==sha(root/'metrics.tsv'),'Completion record changed')
    splitpath=project/'metadata/ML/splits/sample_split_assignments.tsv'
    split=read(splitpath);lookup={r['IID']:r for r in split}
    test={r['IID']:r for r in split if r['PARTITION']=='test'}
    require(len(test)==501 and len(lookup)==2503,'Sample counts')
    test_groups=sorted({r['FAMILY_GROUP'] for r in test.values()})
    require(len(test_groups)==365,'Family count')
    require(set(test_groups).isdisjoint({r['FAMILY_GROUP'] for r in split if r['PARTITION']=='train'}),'Family leakage')
    group_index={g:i for i,g in enumerate(test_groups)}
    group_pop={}
    for r in test.values():
        g,pop=r['FAMILY_GROUP'],r['SUPERPOP']
        require(g not in group_pop or group_pop[g]==pop,'Family crosses strata')
        group_pop[g]=pop
    seed,replicates=20261011,10000
    rng=np.random.default_rng(seed);weights=np.zeros((replicates,365),dtype=np.int32)
    for pop in CLASSES:
        ix=np.array([group_index[g] for g in test_groups if group_pop[g]==pop])
        weights[:,ix]=rng.multinomial(len(ix),np.ones(len(ix))/len(ix),size=replicates)
        require((weights[:,ix].sum(axis=1)==len(ix)).all(),'Stratum weights')
    data=read(root/'metrics.tsv')
    require(len(data)==72 and len({(r['dataset'],r['partition'],r['model']) for r in data})==72,'Fit count')
    prediction_hashes={};new_dist={};new_point={};folds=defaultdict(list)
    for r in data:
        name=f"{r['dataset']}_{r['partition']}_{r['model']}"
        saved=json.loads((root/'fits'/(name+'.complete.json')).read_text())
        require(saved['policy_sha256']==complete['policy_sha256'],'Fit policy changed')
        for filename,digest in saved['files'].items():require(sha(root/'fits'/filename)==digest,'Fit artifact changed: '+filename)
        require(all(str(saved['result'][key])==value for key,value in r.items()),'Checkpoint/table mismatch')
        pfile=root/'fits'/(name+'_predictions.tsv');prediction_hashes[pfile.name]=sha(pfile)
        predictions=read(pfile)
        expected=set(test) if r['partition']=='heldout' else {s['IID'] for s in split if s['PARTITION']=='train'
                    and s['TRAINING_VALIDATION_FOLD']==r['partition'][-1]}
        require(len(predictions)==len(expected) and {p['IID'] for p in predictions}==expected,'Evaluation identities')
        cm=np.zeros((5,5));group_cm=np.zeros((365,5,5))
        for p in predictions:
            s=lookup[p['IID']]
            require(p['FAMILY_GROUP']==s['FAMILY_GROUP'] and p['true_label']==s['SUPERPOP'],'Prediction metadata')
            probs=np.array([float(p['prob_'+c]) for c in CLASSES])
            require(np.isfinite(probs).all() and (probs>=0).all() and (probs<=1).all()
                and abs(probs.sum()-1)<1e-5 and CLASSES[int(probs.argmax())]==p['predicted_label'],'Probabilities')
            i,j=CLASSES.index(p['true_label']),CLASSES.index(p['predicted_label']);cm[i,j]+=1
            if r['partition']=='heldout':group_cm[group_index[s['FAMILY_GROUP']],i,j]+=1
        point=measures(cm)
        require(all(abs(point[j]-float(r[m]))<1e-12 for j,m in enumerate(METRICS)),'Metrics do not reproduce')
        if r['partition']=='heldout':
            key=(r['dataset'],r['model']);new_point[key]=point
            new_dist[key]=measures((weights.astype(float)@group_cm.reshape(365,25)).reshape(replicates,5,5))
        else:folds[(r['dataset'],r['model'])].append(r)
    print('PASS: 72 fit checkpoints and prediction metrics verified, including all 12 held-out fits.',flush=True)
    oldbase=project/'analysis/ML/heldout'
    oldcomplete=json.loads((oldbase/'EVALUATION_COMPLETE.json').read_text())
    for filename,digest in oldcomplete['output_sha256'].items():require(sha(oldbase/filename)==digest,'Original evaluation changed')
    old_dist={};old_point={}
    for r in read(oldbase/'heldout_model_metrics.tsv'):
        key=(r['dataset'],r['model']);pfile=oldbase/'predictions'/f'{key[0]}_{key[1]}.tsv'
        prediction_hashes['original/'+pfile.name]=sha(pfile)
        predictions=read(pfile)
        require(len(predictions)==501 and {p['IID'] for p in predictions}==set(test),'Original participant set')
        group_cm=np.zeros((365,5,5))
        for p in predictions:
            s=test[p['IID']]
            require(p['FAMILY_GROUP']==s['FAMILY_GROUP'] and p['true_superpopulation']==s['SUPERPOP'],'Original metadata')
            group_cm[group_index[s['FAMILY_GROUP']],CLASSES.index(p['true_superpopulation']),CLASSES.index(p['predicted_superpopulation'])]+=1
        point=measures(group_cm.sum(axis=0))
        require(all(abs(point[j]-float(r[m]))<1e-12 for j,m in enumerate(METRICS)),'Original metrics differ')
        old_point[key]=point
        old_dist[key]=measures((weights.astype(float)@group_cm.reshape(365,25)).reshape(replicates,5,5))
    def contrast_record(context,dataset,model,point,distribution):
        result=[]
        for j,m in enumerate(METRICS):
            lo,hi=np.quantile(distribution[:,j],[.025,.975],method='linear')
            result.append(dict(comparison=context,dataset=dataset,model=model,metric=m,difference=float(point[j]),
                CI95_lower=float(lo),CI95_upper=float(hi)))
        return result
    changes=[];interval_contrasts=[]
    for key in new_point:
        changes+=contrast_record('training-only filtering minus original cohort-wide filtering',*key,
                                  new_point[key]-old_point[key],new_dist[key]-old_dist[key])
    for label,points,distributions in [('original',old_point,old_dist),('training_only',new_point,new_dist)]:
        for locus in ['combined','BRCA1','BRCA2']:
            for model in ['logistic','xgboost']:
                gene=(locus+'_gene',model);extended=(locus+'_flank1Mb',model)
                interval_contrasts+=contrast_record(label+': extended minus gene',locus,model,
                    points[extended]-points[gene],distributions[extended]-distributions[gene])
    cv=[]
    for (dataset,model),rs in folds.items():
        require(len(rs)==5,'CV fold count')
        record=dict(dataset=dataset,model=model,folds=5)
        for m in METRICS:
            record['mean_'+m]=float(np.mean([float(r[m]) for r in rs]))
            record['mean_original_'+m]=float(np.mean([float(r['original_'+m]) for r in rs]))
        cv.append(record)
    write(out/'paired_filtering_changes.tsv',changes)
    write(out/'paired_interval_contrasts.tsv',interval_contrasts)
    write(out/'CV_descriptive_summary.tsv',cv)
    policy=dict(seed=seed,replicates=replicates,unit='Super-population-stratified documented family-group bootstrap; same weights for all original and new predictions.',
        CI='Conditional 95% percentile intervals; numpy quantile linear; no formal hypothesis tests or multiple-testing adjustment.',
        limitations='Fixed model settings, training data and one participant split. Five CV fits overlap and are not independent validation. No retraining during bootstrap. Does not redo matched-marker, LD-pruned or ranking analyses under training-only ascertainment.',
        fit_policy_sha256=complete['policy_sha256'],script_sha256=sha(Path(__file__)),split_sha256=sha(splitpath),
        predictions_sha256=prediction_hashes,numpy_version=np.__version__)
    (out/'policy.json').write_text(json.dumps(policy,indent=2)+'\n')
    np.savez_compressed(out/'distributions.npz',family_group_weights=weights,family_group_ids=np.array(test_groups),
        **{'new__'+d+'__'+m:v for (d,m),v in new_dist.items()},**{'original__'+d+'__'+m:v for (d,m),v in old_dist.items()})
    report=dict(verified_fits=72,heldout_new=12,heldout_original=12,bootstrap_replicates=replicates,
        filtering_change_intervals=len(changes),interval_contrast_intervals=len(interval_contrasts),no_models_refitted=True,
        output_sha256={name:sha(out/name) for name in ['paired_filtering_changes.tsv','paired_interval_contrasts.tsv','CV_descriptive_summary.tsv','policy.json','distributions.npz']})
    (out/'COMPLETE.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
    print('COMBINED HELDOUT CONTRASTS:')
    print(json.dumps([r for r in interval_contrasts if r['dataset']=='combined'],indent=2))
    print('COMBINED FILTERING CHANGES:')
    print(json.dumps([r for r in changes if r['dataset'].startswith('combined')],indent=2))


if __name__=='__main__':main()
