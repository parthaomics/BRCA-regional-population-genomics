"""Paired stratified family bootstrap of the fixed matched-marker predictions.

Primary estimand: mean of 30 panel-specific metric differences from the fixed
gene baseline (not the metric of averaged/ensembled predictions). Panel draws
are held fixed during the participant bootstrap; their spread is separate.
"""
import os
for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '4'
import argparse
import csv
import hashlib
import json
from pathlib import Path
import numpy as np

CLASSES = ['AFR', 'AMR', 'EAS', 'EUR', 'SAS']
METRICS = ['accuracy', 'macro_F1']


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, records):
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(records[0]), delimiter='\t')
        w.writeheader()
        w.writerows(records)


def measures(cm):
    tp = np.diagonal(cm, axis1=-2, axis2=-1)
    support = cm.sum(axis=-1)
    predicted = cm.sum(axis=-2)
    require((support > 0).all(), 'A bootstrap sample has an absent class')
    # 2TP/(true support + predicted support) equals class-specific F1.
    f1 = 2 * tp / (support + predicted)
    return np.stack([tp.sum(axis=-1) / support.sum(axis=-1), f1.mean(axis=-1)], axis=-1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', type=Path, required=True)
    parser.add_argument('--analysis', type=Path, required=True)
    args = parser.parse_args()
    base = args.analysis.resolve()
    full = base / 'full_run'
    out = base / 'paired_bootstrap'
    out.mkdir(exist_ok=True)
    split_path = args.project / 'metadata/ML/splits/sample_split_assignments.tsv'
    assignments = read(split_path)
    test = {r['IID']: r for r in assignments if r['PARTITION'] == 'test'}
    require(len(test) == 501, 'Test participant count')
    training_groups = {r['FAMILY_GROUP'] for r in assignments if r['PARTITION'] == 'train'}
    groups = sorted({r['FAMILY_GROUP'] for r in test.values()})
    require(len(groups) == 365 and training_groups.isdisjoint(groups), 'Family partition')
    group_index = {g: j for j, g in enumerate(groups)}
    group_pop = {}
    for r in test.values():
        g, pop = r['FAMILY_GROUP'], r['SUPERPOP']
        require(g not in group_pop or group_pop[g] == pop, 'Family crosses strata')
        group_pop[g] = pop
    data = read(full / 'metrics.tsv')
    require(len(data) == 122 and len({(r['panel_id'], r['model']) for r in data}) == 122,
            'Expected 122 unique completed model fits')
    seed, replicates = 20261011, 10000
    policy = dict(seed=seed, bootstrap_replicates=replicates, family_groups=365, test_participants=501,
        unit='Documented family group, sampled with replacement within super-population; retain all members.',
        shared_weights='Identical group multiplicities across all panels and both algorithms.',
        estimand='For each model and region type, average the 30 panel-specific accuracy or macro F1 differences from the gene baseline; no prediction ensembling.',
        CI='95% percentile interval using numpy quantile method linear; descriptive intervals, no multiplicity-adjusted inference.',
        conditioning='Fixed training data, fitted models, participant split and observed 30-panel set. No model refitting and no resampling of marker panels.',
        panel_variation='SD/min/max of panel point differences reported separately; neither SD nor range is a confidence interval.',
        limitation='Does not include training/split uncertainty, finite-panel Monte Carlo uncertainty, independent validation, LD control or ranking reproducibility.',
        numpy_version=np.__version__, script_sha256=sha(Path(__file__)),
        metrics_sha256=sha(full / 'metrics.tsv'), split_sha256=sha(split_path),
        panel_plan_sha256=sha(base / 'panel_variants.tsv'), protocol_sha256=sha(base / 'protocol.json'))
    policy_path = out / 'policy.json'
    if policy_path.exists():
        require(json.loads(policy_path.read_text()) == policy, 'Existing bootstrap policy differs')
    else:
        policy_path.write_text(json.dumps(policy, indent=2)+'\n')
    rng = np.random.default_rng(seed)
    weights = np.zeros((replicates, len(groups)), dtype=np.int32)
    strata = []
    for pop in CLASSES:
        index = np.array([group_index[g] for g in groups if group_pop[g] == pop])
        require(len(index) > 0, 'Absent stratum')
        weights[:, index] = rng.multinomial(len(index), np.ones(len(index))/len(index), size=replicates)
        require((weights[:, index].sum(axis=1) == len(index)).all(), 'Incorrect stratum resampling')
        strata.append(dict(super_population=pop, family_groups=len(index),
                           participants=sum(r['SUPERPOP'] == pop for r in test.values())))
    float_weights = weights.astype(np.float64)
    distributions, points, intervals, prediction_hashes = {}, {}, [], {}
    reference_ids = None
    for row in data:
        key = (row['panel_id'], row['model'])
        file = full / f'{key[0]}_{key[1]}_predictions.tsv'
        digest = sha(file)
        require(digest == row['predictions_sha256'], 'Prediction file changed: '+file.name)
        prediction_hashes[file.name] = digest
        saved = read(file)
        require(len(saved) == 501 and {r['IID'] for r in saved} == set(test), 'Prediction sample set')
        ids = [r['IID'] for r in saved]
        if reference_ids is None:
            reference_ids = ids
        require(ids == reference_ids, 'Prediction sample ordering differs')
        group_cm = np.zeros((365, 5, 5), dtype=np.float64)
        for r in saved:
            s = test[r['IID']]
            require(r['FAMILY_GROUP'] == s['FAMILY_GROUP'] and r['true_label'] == s['SUPERPOP'], 'Metadata mismatch')
            probs = np.array([float(r['prob_'+c]) for c in CLASSES])
            require(np.isfinite(probs).all() and (probs >= 0).all() and (probs <= 1).all()
                    and abs(probs.sum()-1) < 1e-5, 'Invalid probabilities')
            require(CLASSES[int(probs.argmax())] == r['predicted_label'], 'Prediction/probability mismatch')
            group_cm[group_index[s['FAMILY_GROUP']], CLASSES.index(s['SUPERPOP']), CLASSES.index(r['predicted_label'])] += 1
        point = measures(group_cm.sum(axis=0))
        for j, metric in enumerate(METRICS):
            require(abs(point[j]-float(row[metric])) < 1e-12, 'Point estimate mismatch')
        simulated = (float_weights @ group_cm.reshape(365, 25)).reshape(replicates, 5, 5)
        dist = measures(simulated)
        require(np.isfinite(dist).all(), 'Nonfinite bootstrap metric')
        # Independently check a bootstrap draw by explicitly weighting rows.
        sample_weights = np.array([weights[0, group_index[test[i]['FAMILY_GROUP']]] for i in ids])
        truth = np.array([CLASSES.index(r['true_label']) for r in saved])
        prediction = np.array([CLASSES.index(r['predicted_label']) for r in saved])
        direct_accuracy = np.sum(sample_weights*(truth == prediction))/sample_weights.sum()
        direct_f1 = []
        for c in range(5):
            tp = sample_weights[(truth == c) & (prediction == c)].sum()
            denom = sample_weights[truth == c].sum()+sample_weights[prediction == c].sum()
            direct_f1.append(2*tp/denom)
        require(np.allclose(dist[0], [direct_accuracy, np.mean(direct_f1)], rtol=0, atol=1e-12), 'Direct bootstrap check failed')
        distributions[key], points[key] = dist, point
        for j, metric in enumerate(METRICS):
            lo, hi = np.quantile(dist[:, j], [.025, .975], method='linear')
            intervals.append(dict(panel_id=key[0], model=key[1], metric=metric,
                estimate=float(point[j]), CI95_lower=float(lo), CI95_upper=float(hi)))
        print('VERIFIED:', *key, flush=True)
    individual, primary = [], []
    for model in ['logistic', 'xgboost']:
        baseline = ('gene_fixed', model)
        for kind in ['extended', 'flank_only']:
            keys = [(f'{kind}_{draw:03d}', model) for draw in range(1, 31)]
            differences = np.stack([distributions[k]-distributions[baseline] for k in keys])
            point_differences = np.stack([points[k]-points[baseline] for k in keys])
            mean_distribution = differences.mean(axis=0)
            for j, metric in enumerate(METRICS):
                for index, key in enumerate(keys):
                    lo, hi = np.quantile(differences[index, :, j], [.025, .975], method='linear')
                    individual.append(dict(panel_id=key[0], model=model, metric=metric,
                        difference_from_gene=float(point_differences[index, j]), CI95_lower=float(lo), CI95_upper=float(hi)))
                lo, hi = np.quantile(mean_distribution[:, j], [.025, .975], method='linear')
                values = point_differences[:, j]
                primary.append(dict(panel_type=kind, model=model, metric=metric, panels=30,
                    baseline_estimate=float(points[baseline][j]),
                    mean_panel_estimate=float(np.mean([points[k][j] for k in keys])),
                    mean_difference_from_gene=float(values.mean()), CI95_lower=float(lo), CI95_upper=float(hi),
                    panel_difference_SD=float(values.std(ddof=1)),
                    panel_difference_min=float(values.min()), panel_difference_max=float(values.max())))
    # Reconcile the gene baseline intervals with the original published-analysis bootstrap.
    old_path = args.project / 'analysis/ML/heldout/bootstrap/heldout_metric_CIs.tsv'
    reconciled = 0
    if old_path.exists():
        original = {(r['model'], r['metric']): r for r in read(old_path)
                    if r['dataset'] == 'combined_gene' and r['metric'] in METRICS}
        for r in intervals:
            if r['panel_id'] == 'gene_fixed':
                old = original[(r['model'], r['metric'])]
                require(all(abs(float(old[k])-r[k]) < 1e-12 for k in ['estimate', 'CI95_lower', 'CI95_upper']),
                        'Original gene bootstrap did not reproduce')
                reconciled += 1
    write(out / 'primary_mean_differences.tsv', primary)
    write(out / 'per_panel_paired_differences.tsv', individual)
    write(out / 'per_panel_metric_intervals.tsv', intervals)
    write(out / 'strata.tsv', strata)
    np.savez_compressed(out / 'bootstrap_distributions.npz', family_group_weights=weights,
        family_group_ids=np.array(groups), **{pid+'__'+model: value for (pid, model), value in distributions.items()})
    complete = dict(status='complete', verified_prediction_files=122, bootstrap_replicates=replicates,
        original_baseline_intervals_reproduced=reconciled, no_models_refitted=True,
        policy_sha256=sha(policy_path), prediction_sha256=prediction_hashes,
        output_sha256={p.name: sha(p) for p in out.iterdir() if p.name != 'COMPLETE.json' and p.is_file()})
    (out / 'COMPLETE.json').write_text(json.dumps(complete, indent=2)+'\n')
    print('\nPRIMARY RESULTS (proportions, not percentages):', flush=True)
    print(json.dumps(primary, indent=2))
    print('BOOTSTRAP COMPLETE: 10000 shared stratified family resamples; 8 primary intervals; 240 panel-specific difference intervals.', flush=True)
    print('No models refitted. Marker-panel spread is separate from conditional test-sample uncertainty.', flush=True)


if __name__ == '__main__':
    main()
