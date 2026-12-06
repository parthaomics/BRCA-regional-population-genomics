"""Conditional paired family bootstrap for LD-pruned matched-count panels.

Compare means of panel-specific metrics, not ensemble predictions. The observed
30 draws per inventory are fixed; their spread is not participant uncertainty.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from bootstrap_matched_markers import CLASSES, METRICS, require, read, sha, write, measures


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', type=Path, required=True)
    parser.add_argument('--analysis', type=Path, required=True)
    args = parser.parse_args()
    base = args.analysis.resolve()
    full = base/'ld_control/classification'
    out = full/'paired_bootstrap'
    out.mkdir(exist_ok=True)
    complete = json.loads((full/'COMPLETE.json').read_text())
    require(complete['models'] == 180 and complete['policy_sha256'] == sha(full/'policy.json')
            and complete['metrics_sha256'] == sha(full/'metrics.tsv'), 'Classification record changed')
    split_path = args.project/'metadata/ML/splits/sample_split_assignments.tsv'
    assignments = read(split_path)
    test = {r['IID']:r for r in assignments if r['PARTITION']=='test'}
    groups = sorted({r['FAMILY_GROUP'] for r in test.values()})
    require(len(test)==501 and len(groups)==365, 'Participant/family counts')
    require(set(groups).isdisjoint({r['FAMILY_GROUP'] for r in assignments if r['PARTITION']=='train'}), 'Family leakage')
    group_index = {g:i for i,g in enumerate(groups)}
    group_pop = {}
    for r in test.values():
        g,pop = r['FAMILY_GROUP'],r['SUPERPOP']
        require(g not in group_pop or group_pop[g]==pop, 'Family crosses strata')
        group_pop[g]=pop
    seed,replicates=20261011,10000
    rng=np.random.default_rng(seed)
    weights=np.zeros((replicates,365),dtype=np.int32)
    for pop in CLASSES:
        index=np.array([group_index[g] for g in groups if group_pop[g]==pop])
        weights[:,index]=rng.multinomial(len(index),np.ones(len(index))/len(index),size=replicates)
        require((weights[:,index].sum(axis=1)==len(index)).all(),'Stratum weights')
    # Exact cross-check against the earlier matched-count bootstrap resamples.
    earlier=base/'paired_bootstrap/bootstrap_distributions.npz'
    if earlier.exists():
        with np.load(earlier) as previous:
            require(np.array_equal(previous['family_group_ids'],np.array(groups))
                    and np.array_equal(previous['family_group_weights'],weights),'Earlier bootstrap weights differ')
    policy=dict(seed=seed,replicates=replicates,test_participants=501,family_groups=365,
        bootstrap='Resample documented family groups within super-population, preserving all members; identical weights across every fitted panel and algorithm.',
        estimand='Mean of 30 panel-specific accuracy/macro F1 values in extended or flank-only inventory minus mean of 30 gene-panel values. Not a metric of averaged predictions.',
        CI='Conditional 95% percentile intervals; numpy quantile linear. No formal hypothesis tests or multiple-comparison adjustment.',
        conditioning='Fixed participant split, training data, fitted models and observed marker draws. No models refitted and no marker panels resampled.',
        panel_spread='Separate SD/min/max of panel point metrics. Overlapping or duplicate marker panels are not independent participant replications.',
        limitations='Does not include model-training, split or finite-panel Monte Carlo uncertainty. Pooled LD pruning within 500kb and count matching do not match MAF or ensure ancestry-specific independence. Ranking reproducibility remains outstanding.',
        source_sha256={name:sha(full/name) for name in ['COMPLETE.json','metrics.tsv','policy.json','panel_variants.tsv']},
        split_sha256=sha(split_path),script_sha256=sha(Path(__file__)),
        helper_sha256=sha(Path(__file__).with_name('bootstrap_matched_markers.py')),numpy_version=np.__version__)
    policy_path=out/'policy.json'
    if policy_path.exists():
        require(json.loads(policy_path.read_text())==policy,'Existing bootstrap policy differs')
    else:
        policy_path.write_text(json.dumps(policy,indent=2)+'\n')
    data=read(full/'metrics.tsv')
    require(len(data)==180 and len({(r['panel_id'],r['model']) for r in data})==180,'Model count')
    distributions,points,hashes={}, {}, {}
    reference=None
    for row in data:
        key=(row['panel_id'],row['model'])
        path=full/f'{key[0]}_{key[1]}_predictions.tsv'
        digest=sha(path)
        require(digest==row['predictions_sha256'],'Prediction changed: '+path.name)
        hashes[path.name]=digest
        predictions=read(path)
        require(len(predictions)==501 and {r['IID'] for r in predictions}==set(test),'Sample identity set')
        identities=[(r['IID'],r['FAMILY_GROUP'],r['true_label']) for r in predictions]
        if reference is None:reference=identities
        require(identities==reference,'Prediction row identities differ')
        require(int(row['candidate_features'])==int(row['retained_features'])==86,'Predictor count')
        group_cm=np.zeros((365,5,5),dtype=float)
        for r in predictions:
            s=test[r['IID']]
            require(r['FAMILY_GROUP']==s['FAMILY_GROUP'] and r['true_label']==s['SUPERPOP'],'Metadata mismatch')
            probabilities=np.array([float(r['prob_'+c]) for c in CLASSES])
            require(np.isfinite(probabilities).all() and (probabilities>=0).all()
                    and (probabilities<=1).all() and abs(probabilities.sum()-1)<1e-5,'Probabilities')
            require(CLASSES[int(probabilities.argmax())]==r['predicted_label'],'Predicted class mismatch')
            group_cm[group_index[s['FAMILY_GROUP']],CLASSES.index(s['SUPERPOP']),CLASSES.index(r['predicted_label'])]+=1
        point=measures(group_cm.sum(axis=0))
        require(all(abs(point[j]-float(row[m]))<1e-12 for j,m in enumerate(METRICS)),'Stored metrics differ')
        simulated=(weights.astype(float)@group_cm.reshape(365,25)).reshape(replicates,5,5)
        dist=measures(simulated)
        # Direct observation-weighted check independent of grouped matrix multiplication.
        w=np.array([weights[0,group_index[r['FAMILY_GROUP']]] for r in predictions])
        truth=np.array([r['true_label'] for r in predictions]);pred=np.array([r['predicted_label'] for r in predictions])
        direct_accuracy=w[truth==pred].sum()/w.sum()
        direct_macro=np.mean([2*w[(truth==c)&(pred==c)].sum()/(w[truth==c].sum()+w[pred==c].sum()) for c in CLASSES])
        require(np.allclose(dist[0],[direct_accuracy,direct_macro],atol=1e-12,rtol=0),'Direct bootstrap check')
        distributions[key],points[key]=dist,point
    result,spread=[],[]
    for model in ['logistic','xgboost']:
        means,mean_points={},{}
        for kind in ['gene','extended','flank_only']:
            keys=[(f'{kind}_{d:03d}',model) for d in range(1,31)]
            values=np.stack([points[k] for k in keys])
            means[kind]=np.mean([distributions[k] for k in keys],axis=0)
            mean_points[kind]=values.mean(axis=0)
            for j,m in enumerate(METRICS):
                spread.append(dict(inventory=kind,model=model,metric=m,panels=30,mean=float(values[:,j].mean()),
                    SD=float(values[:,j].std(ddof=1)),minimum=float(values[:,j].min()),maximum=float(values[:,j].max())))
        for kind in ['extended','flank_only']:
            delta=means[kind]-means['gene']
            point=mean_points[kind]-mean_points['gene']
            for j,m in enumerate(METRICS):
                lo,hi=np.quantile(delta[:,j],[.025,.975],method='linear')
                result.append(dict(inventory=kind,model=model,metric=m,mean_gene_estimate=float(mean_points['gene'][j]),
                    mean_comparison_estimate=float(mean_points[kind][j]),mean_difference_from_gene=float(point[j]),
                    CI95_lower=float(lo),CI95_upper=float(hi)))
    write(out/'primary_mean_differences.tsv',result)
    write(out/'panel_sampling_spread.tsv',spread)
    np.savez_compressed(out/'distributions.npz',family_group_weights=weights,family_group_ids=np.array(groups),
                        **{pid+'__'+model:v for (pid,model),v in distributions.items()})
    (out/'COMPLETE.json').write_text(json.dumps(dict(status='complete',verified_predictions=180,
        bootstrap_replicates=replicates,no_models_refitted=True,policy_sha256=sha(policy_path),prediction_sha256=hashes,
        output_sha256={name:sha(out/name) for name in ['primary_mean_differences.tsv','panel_sampling_spread.tsv','distributions.npz']}),indent=2)+'\n')
    print(json.dumps(result,indent=2))
    print('COMPLETE: 180 prediction files verified; 10000 shared family resamples; 8 paired intervals. No models refitted.')


if __name__=='__main__':
    main()
