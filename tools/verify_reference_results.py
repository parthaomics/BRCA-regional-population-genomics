"""Verify archived identities, allocations, predictions and fold rankings.

Uses the standard library only. This is an independent audit of saved results,
not a model-fitting or raw-genotype reproduction command.
"""
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
import statistics

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / 'reference_results'
CLASSES = ('AFR', 'AMR', 'EAS', 'EUR', 'SAS')

def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))

def require(condition, message):
    if not condition:
        raise ValueError(message)

def close(a, b, message):
    require(math.isclose(float(a), float(b), abs_tol=1e-10, rel_tol=1e-10), message)

def metrics(table):
    matrix = [[0]*5 for _ in CLASSES]
    for r in table:
        matrix[CLASSES.index(r['true_superpopulation'])][
            CLASSES.index(r['predicted_superpopulation'])] += 1
    support = [sum(row) for row in matrix]
    predicted = [sum(row[j] for row in matrix) for j in range(5)]
    recall = [matrix[j][j]/support[j] for j in range(5)]
    f1 = [2*matrix[j][j]/(support[j]+predicted[j]) for j in range(5)]
    n = sum(support)
    return {'accuracy':sum(matrix[j][j] for j in range(5))/n,
            'balanced_accuracy':statistics.mean(recall),
            'macro_F1':statistics.mean(f1),
            'weighted_F1':sum(f*s for f,s in zip(f1,support))/n}

def main():
    manifest = ROOT/'provenance/package_sha256.json'
    require(manifest.is_file(), 'Package manifest missing')
    entries = json.loads(manifest.read_text())
    for relative, expected in entries.items():
        path = ROOT / relative
        require(path.is_file(), f'Missing packaged file: {relative}')
        require(hashlib.sha256(path.read_bytes()).hexdigest() == expected,
                f'Packaged file changed: {relative}')
    print(f'PASS: {len(entries)} packaged file hashes')

    split = rows(ROOT/'provenance/metadata/ML/splits/sample_split_assignments.tsv')
    require(len(split) == len({r['IID'] for r in split}) == 2503, 'Sample identities')
    train = [r for r in split if r['PARTITION']=='train']
    test = [r for r in split if r['PARTITION']=='test']
    require(len(train)==2002 and len(test)==501, 'Train/test counts')
    require({r['FAMILY_GROUP'] for r in train}.isdisjoint(
        {r['FAMILY_GROUP'] for r in test}), 'Family crosses train/test boundary')
    require(len({r['FAMILY_GROUP'] for r in split})==1822, 'Family-group count')
    require({c:sum(r['SUPERPOP']==c for r in test) for c in CLASSES} ==
            dict(zip(CLASSES,[132,69,101,101,98])), 'Test population counts')
    for fold, expected in enumerate([400,400,399,402,401],1):
        validation=[r for r in train if int(r['TRAINING_VALIDATION_FOLD'])==fold]
        fitting=[r for r in train if int(r['TRAINING_VALIDATION_FOLD'])!=fold]
        require(len(validation)==expected, f'Fold {fold} count')
        require({r['FAMILY_GROUP'] for r in validation}.isdisjoint(
            {r['FAMILY_GROUP'] for r in fitting}), f'Fold {fold} family boundary')
    print('PASS: 2,503 samples; 1,822 groups; all allocation boundaries')

    base=RESULTS/'analysis/ML/training_CV'
    scores=rows(base/'CV_fold_scores.tsv')
    summaries=rows(base/'CV_configuration_summary.tsv')
    selected=rows(base/'CV_selected_configurations.tsv')
    require((len(scores),len(summaries),len(selected))==(120,24,12), 'CV counts')
    lookup={}
    for summary in summaries:
        key=(summary['dataset'],summary['configuration'])
        require(key not in lookup, 'Duplicate CV configuration')
        lookup[key]=summary
        subset=[r for r in scores if (r['dataset'],r['configuration'])==key]
        require(len(subset)==5, 'CV fold count')
        for r in subset:
            checkpoint=json.loads((base/'checkpoints'/
                f"{r['dataset']}_{r['configuration']}_fold{r['fold']}.json").read_text())
            for k,v in r.items():
                if isinstance(checkpoint[k],(int,float)): close(v,checkpoint[k],f'CV checkpoint {k}')
                else: require(v==checkpoint[k],f'CV checkpoint {k}')
        for metric in ['accuracy','balanced_accuracy','macro_F1','weighted_F1']:
            values=[float(r[metric]) for r in subset]
            close(summary['mean_'+metric],statistics.mean(values),'CV mean')
            close(summary['SD_'+metric],statistics.stdev(values),'CV SD')
    policy=json.loads((base/'CV_policy.json').read_text())
    order=[r[0] for r in policy['configs']]
    for winner in selected:
        candidates=[r for r in summaries if r['dataset']==winner['dataset']
                    and r['model']==winner['model']]
        candidates.sort(key=lambda r:order.index(r['configuration']))
        require(winner==max(candidates,key=lambda r:float(r['mean_macro_F1'])),
                'CV winner or tie handling')
    print('PASS: 120 CV checkpoints; 24 summaries; 12 selected configurations')

    heldout=RESULTS/'analysis/ML/heldout'
    reports=rows(heldout/'heldout_model_metrics.tsv')
    require(len(reports)==12,'Held-out model count')
    test_lookup={r['IID']:r for r in test}
    intervals=rows(heldout/'bootstrap/heldout_metric_CIs.tsv')
    for report in reports:
        table=rows(heldout/'predictions'/f"{report['dataset']}_{report['model']}.tsv")
        require(len(table)==len({r['IID'] for r in table})==501,'Prediction count')
        require({r['IID'] for r in table}==set(test_lookup),'Prediction membership')
        for r in table:
            expected=test_lookup[r['IID']]
            require(r['true_superpopulation']==expected['SUPERPOP'],'Prediction label')
            require(r['FAMILY_GROUP']==expected['FAMILY_GROUP'],'Prediction family')
            probs=[float(r['probability_'+c]) for c in CLASSES]
            require(all(math.isfinite(v) and 0<=v<=1 for v in probs),'Invalid probability')
            require(abs(sum(probs)-1)<1e-5,'Probability sum')
            require(CLASSES[max(range(5),key=lambda j:probs[j])]==
                    r['predicted_superpopulation'],'Probability argmax')
        computed=metrics(table)
        for key,value in computed.items():
            close(value,report[key],f"Held-out metric {report['dataset']} {key}")
            ci=[r for r in intervals if r['dataset']==report['dataset']
                and r['model']==report['model'] and r['metric']==key]
            require(len(ci)==1,'CI row identity')
            close(ci[0]['estimate'],value,'CI point estimate')
            require(0<=float(ci[0]['CI95_lower'])<=float(ci[0]['CI95_upper'])<=1,
                    'Invalid interval limits')
            require(int(ci[0]['bootstrap_replicates'])==10000,'Bootstrap count')
    print('PASS: 6,012 saved predictions; all four metrics for each of 12 models')
    print('NOTE: interval point estimates checked; bootstrap draws were not regenerated')

    stability=RESULTS/'analysis/ML/SHAP_stability'
    ranks=rows(stability/'variant_ranking_stability.tsv')
    require(len(ranks)==43640,'Ranking row count')
    summaries=rows(stability/'stability_model_summary.tsv')
    overlaps=rows(stability/'fold_top50_overlap.tsv')
    require(len(summaries)==6 and len(overlaps)==60,'Stability summary counts')
    for summary in summaries:
        group=[r for r in ranks if r['dataset']==summary['dataset']]
        require(len(group)==len({r['variant_ID'] for r in group})==
                int(summary['candidate_features']),'Ranking identities')
        tops=[]
        for fold in range(1,6):
            top={r['variant_ID'] for r in group
                 if r[f'fold{fold}_positive_SHAP_rank'] not in ('','NA','nan')
                 and 0<float(r[f'fold{fold}_positive_SHAP_rank'])<=50}
            require(len(top)==50,'Top-50 size')
            tops.append(top)
        for r in group:
            require(sum(r['variant_ID'] in top for top in tops)==int(r['folds_in_top50']),
                    'Variant recurrence')
        values=[]
        for a,b in itertools.combinations(range(5),2):
            intersection=len(tops[a]&tops[b]); union=len(tops[a]|tops[b])
            value=intersection/union;values.append(value)
            saved=[r for r in overlaps if r['dataset']==summary['dataset'] and
                   int(r['fold_A'])==a+1 and int(r['fold_B'])==b+1]
            require(len(saved)==1,'Pairwise overlap identity')
            require(int(saved[0]['intersection'])==intersection and
                    int(saved[0]['union'])==union,'Pairwise overlap counts')
            close(saved[0]['Jaccard'],value,'Jaccard')
        require(len(set.intersection(*tops))==int(summary['variants_in_top50_all_five_folds']),
                'All-fold recurrence')
        require(len(set.union(*tops))==int(summary['variants_in_top50_any_fold']),
                'Any-fold recurrence')
        close(summary['mean_pairwise_top50_Jaccard'],statistics.mean(values),'Mean Jaccard')
        close(summary['minimum_pairwise_top50_Jaccard'],min(values),'Min Jaccard')
        close(summary['maximum_pairwise_top50_Jaccard'],max(values),'Max Jaccard')
    print('PASS: 43,640 variant recurrence rows; all 60 fold-pair overlaps recomputed')
    fst=rows(RESULTS/'tables/FST_all_pairwise_estimates.tsv')
    for report in rows(RESULTS/'tables/FST_descriptive_summary.tsv'):
        group=[r for r in fst if all(r[k]==report[k] for k in ['gene','dataset','resolution'])]
        values=[float(r['WC_FST']) for r in group]
        require(len(values)==int(report['population_pairs']), 'FST pair count')
        require(len({tuple(sorted([r['POP1'],r['POP2']])) for r in group})==len(values),
                'FST pair uniqueness')
        close(statistics.mean(values),report['descriptive_mean_pairwise_FST'],'FST descriptive mean')
        close(statistics.median(values),report['median_pairwise_FST'],'FST median')
        close(min(values),report['lowest_FST'],'FST minimum')
        close(max(values),report['highest_FST'],'FST maximum')
        require(sum(v<0 for v in values)==int(report['negative_estimates']),'FST negatives')
    print('PASS: FST descriptive summaries reconciled to saved pairwise estimates')
    haplotypes=rows(RESULTS/'tables/haplotypes/block_haplotype_frequencies.tsv')
    sample_counts=dict(zip(CLASSES,[660,347,504,503,489]))
    blocks={r['block_ID'] for r in haplotypes}
    require(len(blocks)==20,'Distinct haplotype marker sets')
    for block in blocks:
        group=[r for r in haplotypes if r['block_ID']==block]
        require(len({r['REF_ALT_code'] for r in group})==len(group),'Duplicate haplotype codes')
        for r in group:
            require(sum(int(r['count_'+c]) for c in CLASSES)==int(r['total_count']),
                    'Total haplotype count')
            for c in CLASSES:
                close(int(r['count_'+c])/(2*sample_counts[c]),r['frequency_'+c],
                      'Haplotype frequency denominator')
        for c in CLASSES:
            require(sum(int(r['count_'+c]) for r in group)==2*sample_counts[c],
                    'All haplotypes must account for all chromosomes')
    print('PASS: haplotype counts and frequency denominators for 20 marker sets in five groups')
    print('Reference-result verification complete; no raw-data analysis or refitting performed.')

if __name__=='__main__':
    main()
