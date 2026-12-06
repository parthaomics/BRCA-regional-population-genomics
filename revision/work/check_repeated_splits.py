"""Verify repeated-allocation outputs and report descriptive paired contrasts."""
import argparse
from collections import defaultdict
import itertools
import json
from pathlib import Path
import statistics
import numpy as np
from brca_matched_markers import rows,sha,require,write_tsv,put_json
from bootstrap_matched_markers import measures


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--analysis',required=True,type=Path)
    args=ap.parse_args();root=args.analysis.resolve()/'repeated_splits'
    out=root/'verification';out.mkdir(exist_ok=True)
    complete=json.loads((root/'REPEATED_SPLITS_COMPLETE.json').read_text())
    require(complete['fits']==120 and complete['metrics_sha256']==sha(root/'metrics.tsv')
        and complete['policy_sha256']==sha(root/'policy.json'),'Completion record changed')
    policy=json.loads((root/'policy.json').read_text())
    require(policy['assignment_sha256']==sha(root/'sample_assignments.tsv'),'Assignments changed')
    assignments=defaultdict(dict)
    for r in rows(root/'sample_assignments.tsv'):
        repeat=int(r['repeat']);require(r['IID'] not in assignments[repeat],'Duplicate assignment')
        assignments[repeat][r['IID']]=r
    require(set(assignments)==set(range(1,11)),'Repeat coverage')
    tests=[]
    for repeat,lookup in assignments.items():
        require(len(lookup)==2503,'Cohort size')
        train={r['FAMILY_GROUP'] for r in lookup.values() if r['PARTITION']=='train'}
        test={r['FAMILY_GROUP'] for r in lookup.values() if r['PARTITION']=='test'}
        require(train.isdisjoint(test) and len(train|test)==1822,'Family leakage')
        tests.append({i for i,r in lookup.items() if r['PARTITION']=='test'})
    require(len({tuple(sorted(t)) for t in tests})==10,'Duplicate split')
    features={}
    prep=args.analysis/'training_ascertainment'
    for locus in ['BRCA1','BRCA2']:
        for r in rows(prep/f'{locus}_features.tsv'):features[r['variant_ID']]=r
    eligible_counts={}
    for repeat in range(1,11):
        eligible=rows(root/f'repeat{repeat:02d}_eligible_variants.tsv')
        require(len(eligible)==len({r['variant_ID'] for r in eligible}),'Duplicate eligible variants')
        require(all(.01-1e-12<=float(r['fitting_MAF'])<=.5+1e-12
            and 0<=float(r['fitting_missing_fraction'])<=.05+1e-12 for r in eligible),'Eligibility thresholds')
        for locus in ['combined','BRCA1','BRCA2']:
            for scope in ['gene','flank1Mb']:
                eligible_counts[repeat,f'{locus}_{scope}']=sum(
                    (locus=='combined' or features[r['variant_ID']]['gene_region']==locus) and
                    (scope=='flank1Mb' or int(features[r['variant_ID']]['within_gene_boundaries'])==1) for r in eligible)
    data=rows(root/'metrics.tsv');by_key={}
    require(len(data)==120,'Fit count')
    for r in data:
        repeat=int(r['repeat']);key=(repeat,r['dataset'],r['model'])
        require(key not in by_key,'Duplicate fit');by_key[key]=r
        require(int(r['seed'])==policy['seeds'][repeat-1],'Seed mismatch')
        name=f"repeat{repeat:02d}_{r['dataset']}_{r['model']}"
        saved=json.loads((root/'fits'/(name+'.complete.json')).read_text())
        require(saved['policy_sha256']==complete['policy_sha256'],'Fit policy mismatch')
        for name,digest in saved['files'].items():require(sha(root/'fits'/name)==digest,'Fit artifact changed')
        require(all(str(saved['result'][key])==value for key,value in r.items()),'Metrics/checkpoint mismatch')
        lookup=assignments[repeat]
        test={i for i,s in lookup.items() if s['PARTITION']=='test'}
        name=f"repeat{repeat:02d}_{r['dataset']}_{r['model']}"
        predictions=rows(root/'fits'/(name+'_predictions.tsv'))
        require(len(predictions)==len(test) and {p['IID'] for p in predictions}==test,'Evaluation sample identities')
        require(int(r['evaluation_samples'])==len(test) and int(r['fitting_samples'])==2503-len(test),'Sample counts')
        require(int(r['eligible_features'])==eligible_counts[repeat,r['dataset']],'Feature count mismatch')
        require(0<int(r['retained_features'])<=int(r['eligible_features']),'Retained counts')
        cm=np.zeros((5,5));classes=['AFR','AMR','EAS','EUR','SAS']
        for p in predictions:
            s=lookup[p['IID']]
            require(p['FAMILY_GROUP']==s['FAMILY_GROUP'] and p['true_label']==s['SUPERPOP'],'Metadata mismatch')
            probs=np.array([float(p['prob_'+c]) for c in classes])
            require(np.isfinite(probs).all() and (probs>=0).all() and (probs<=1).all()
                and abs(probs.sum()-1)<1e-5 and classes[int(probs.argmax())]==p['predicted_label'],'Probabilities')
            cm[classes.index(p['true_label']),classes.index(p['predicted_label'])]+=1
        point=measures(cm)
        require(abs(point[0]-float(r['accuracy']))<1e-12 and abs(point[1]-float(r['macro_F1']))<1e-12,'Prediction metrics differ')
    paired=[]
    for repeat in range(1,11):
        for locus in ['combined','BRCA1','BRCA2']:
            for model in ['logistic','xgboost']:
                gene=by_key[repeat,locus+'_gene',model];ext=by_key[repeat,locus+'_flank1Mb',model]
                paired.append(dict(repeat=repeat,locus=locus,model=model,
                    accuracy_extended_minus_gene=float(ext['accuracy'])-float(gene['accuracy']),
                    macro_F1_extended_minus_gene=float(ext['macro_F1'])-float(gene['macro_F1'])))
    summary=[];contrast_summary=[]
    datasets=sorted({r['dataset'] for r in data})
    for dataset in datasets:
        for model in ['logistic','xgboost']:
            rs=[r for r in data if r['dataset']==dataset and r['model']==model]
            require(len(rs)==10,'Dataset repeats')
            for metric in ['accuracy','macro_F1']:
                values=[float(r[metric]) for r in rs]
                summary.append(dict(dataset=dataset,model=model,metric=metric,repeats=10,mean=statistics.mean(values),
                    SD=statistics.stdev(values),minimum=min(values),maximum=max(values)))
    for locus in ['combined','BRCA1','BRCA2']:
        for model in ['logistic','xgboost']:
            rs=[r for r in paired if r['locus']==locus and r['model']==model]
            for metric in ['accuracy','macro_F1']:
                values=[r[metric+'_extended_minus_gene'] for r in rs]
                contrast_summary.append(dict(locus=locus,model=model,metric=metric,repeats=10,
                    mean_difference=statistics.mean(values),SD=statistics.stdev(values),minimum=min(values),maximum=max(values),
                    repeats_positive=sum(v>1e-12 for v in values),repeats_zero=sum(abs(v)<=1e-12 for v in values)))
    overlaps=[len(a&b)/len(a|b) for a,b in itertools.combinations(tests,2)]
    write_tsv(out/'performance_summary.tsv',summary)
    write_tsv(out/'paired_interval_differences.tsv',paired)
    write_tsv(out/'interval_difference_summary.tsv',contrast_summary)
    report=dict(verified_fits=120,verified_allocations=10,original_family_groups=1822,
        test_participants_min=min(map(len,tests)),test_participants_max=max(map(len,tests)),
        test_sample_set_mean_pairwise_Jaccard=statistics.mean(overlaps),
        limitation='All repeats use overlapping members of one cohort. Report SD and ranges descriptively, not as independent-replication confidence intervals. Fixed original model settings; training-only filtering; no repeated LD or ranking controls.',
        outputs_sha256={name:sha(out/name) for name in ['performance_summary.tsv','paired_interval_differences.tsv','interval_difference_summary.tsv']})
    put_json(out/'VERIFICATION.json',report)
    print(json.dumps(report,indent=2))
    print('COMBINED PERFORMANCE:')
    print(json.dumps([r for r in summary if r['dataset'].startswith('combined')],indent=2))
    print('COMBINED PAIRED DIFFERENCES:')
    print(json.dumps([r for r in contrast_summary if r['locus']=='combined'],indent=2))


if __name__=='__main__':main()
