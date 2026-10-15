"""Fixed family-fold model selection. Never decode held-out genotype values."""
import os
for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '4'
import argparse, csv, hashlib, json, time, warnings
from pathlib import Path
from importlib.metadata import version
import numpy as np
from sklearn.pipeline import make_pipeline
from sklearn.feature_selection import VarianceThreshold
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.exceptions import ConvergenceWarning
from sklearn.metrics import accuracy_score, balanced_accuracy_score, f1_score
from xgboost import XGBClassifier
from threadpoolctl import threadpool_limits

def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda: f.read(8*1024*1024), b''): h.update(b)
    return h.hexdigest()

def rows(path):
    with path.open() as f: return list(csv.DictReader(f, delimiter='\t'))

def save_table(path, data):
    tmp = path.with_suffix('.tmp')
    with tmp.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(data[0]), delimiter='\t')
        w.writeheader(); w.writerows(data)
    tmp.replace(path)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--project', default='/mnt/c/BRCA_October26')
    args = ap.parse_args(); p = Path(args.project)
    out = p/'analysis/ML/training_CV'; out.mkdir(parents=True, exist_ok=True)
    checkpoints = out/'checkpoints'; checkpoints.mkdir(exist_ok=True)
    split_path = p/'metadata/ML/splits/sample_split_assignments.tsv'
    assignments = rows(split_path)
    lookup = {r['IID']: r for r in assignments}
    assert len(lookup) == len(assignments) == 2503
    training = [r for r in assignments if r['PARTITION'] == 'train']
    test = [r for r in assignments if r['PARTITION'] == 'test']
    assert len(training) == 2002 and len(test) == 501
    assert {r['FAMILY_GROUP'] for r in training}.isdisjoint({r['FAMILY_GROUP'] for r in test})
    classes = ['AFR', 'AMR', 'EAS', 'EUR', 'SAS']
    configs = [
        ('LR_C0.1', 'logistic', {'C': 0.1}),
        ('LR_C1', 'logistic', {'C': 1.0}),
        ('XGB_d2_n150', 'xgboost', {'max_depth': 2, 'n_estimators': 150}),
        ('XGB_d3_n250', 'xgboost', {'max_depth': 3, 'n_estimators': 250}),
    ]
    sources = [split_path, p/'metadata/ML/ML_requirements_locked.txt']
    for scope in ['gene', 'flank1Mb']:
        sources += [p/f'analysis/ML/genotypes/combined_{scope}_ALT{suffix}'
                    for suffix in ['.raw', '.features.tsv']]
    manifest = {
        'sources': {str(f): sha(f) for f in sources},
        'script_sha256': sha(Path(__file__)),
        'packages': {n: version(n) for n in ['numpy','scikit-learn','xgboost']},
        'configs': configs, 'seed': 20261009,
        'selection': 'highest mean fold macro F1; exact ties retain first listed configuration',
        'preprocessing': 'constant-feature removal within each fitting fold; logistic scaling fitted within fold; no missing calls permitted',
        'interpretation': 'Tuning CV scores are model-selection estimates, not independent final performance. Starting pooled MAF inventory was defined using all 2503 participants.',
        'test_policy': 'skip held-out raw rows before decoding genotype columns; no held-out predictions',
    }
    manifest_path = out/'CV_policy.json'
    canonical = json.dumps(manifest, sort_keys=True, indent=2) + '\n'
    if manifest_path.exists() and manifest_path.read_text() != canonical:
        raise ValueError('Existing CV provenance differs. Do not reuse these checkpoints.')
    manifest_path.write_text(canonical)
    all_scores = []; summaries = []; selections = []
    for scope, expected in [('gene',877), ('flank1Mb',20943)]:
        features = rows(p/f'analysis/ML/genotypes/combined_{scope}_ALT.features.tsv')
        assert len(features) == expected
        ids = []; matrix = []; seen = set()
        with (p/f'analysis/ML/genotypes/combined_{scope}_ALT.raw').open() as f:
            header = next(f).split()
            assert header[6:] == [r['raw_column'] for r in features]
            for line in f:
                # Examine identities first; held-out dosage values are never parsed.
                fields = line.split(None, 2)
                fid, iid = fields[:2]
                assert iid in lookup and iid not in seen and fid == lookup[iid]['FID']
                seen.add(iid)
                if lookup[iid]['PARTITION'] == 'test': continue
                values = line.split()[6:]
                assert len(values) == expected
                x = np.asarray(values, dtype=np.float32)
                assert np.isfinite(x).all() and np.isin(x, [0,1,2]).all()
                ids.append(iid); matrix.append(x)
        assert seen == set(lookup) and len(ids) == 2002
        X = np.stack(matrix); del matrix
        y = np.array([classes.index(lookup[i]['SUPERPOP']) for i in ids])
        folds = np.array([int(lookup[i]['TRAINING_VALIDATION_FOLD']) for i in ids])
        groups = np.array([lookup[i]['FAMILY_GROUP'] for i in ids])
        assert set(folds) == {1,2,3,4,5}
        for locus in ['combined', 'BRCA1', 'BRCA2']:
            columns = np.array([j for j,r in enumerate(features)
                                if locus == 'combined' or r['gene_region'] == locus])
            data = X[:, columns]; dataset = f'{locus}_{scope}'
            print(f'\nDATASET: {dataset}; 2002 training participants; {len(columns)} candidate features', flush=True)
            dataset_summaries = []
            for config_id, family, params in configs:
                config_scores = []
                for fold in range(1,6):
                    fit = folds != fold; valid = folds == fold
                    assert set(groups[fit]).isdisjoint(set(groups[valid]))
                    assert set(y[fit]) == set(y[valid]) == set(range(5))
                    checkpoint = checkpoints/f'{dataset}_{config_id}_fold{fold}.json'
                    if checkpoint.exists():
                        score = json.loads(checkpoint.read_text())
                        assert score['dataset'] == dataset and score['configuration'] == config_id and score['fold'] == fold
                        print(f'RESUME: {dataset} {config_id} fold {fold}', flush=True)
                    else:
                        print(f'FITTING: {dataset} {config_id} fold {fold}/5', flush=True)
                        start = time.monotonic()
                        if family == 'logistic':
                            model = make_pipeline(VarianceThreshold(), StandardScaler(),
                                LogisticRegression(C=params['C'], solver='lbfgs', max_iter=3000, tol=1e-4))
                        else:
                            model = make_pipeline(VarianceThreshold(), XGBClassifier(
                                **params, learning_rate=0.05, subsample=1.0, colsample_bytree=1.0,
                                reg_lambda=1.0, objective='multi:softprob', num_class=5,
                                eval_metric='mlogloss', tree_method='hist', device='cpu',
                                n_jobs=4, random_state=20261009))
                        with warnings.catch_warnings(), threadpool_limits(limits=4):
                            warnings.simplefilter('error', ConvergenceWarning)
                            model.fit(data[fit], y[fit])
                            prob = model.predict_proba(data[valid])
                        assert prob.shape == (sum(valid),5) and np.isfinite(prob).all()
                        assert np.allclose(prob.sum(axis=1),1,atol=1e-5)
                        pred = np.argmax(prob,axis=1)
                        score = dict(dataset=dataset, model=family, configuration=config_id, fold=fold,
                            fitting_samples=int(sum(fit)), validation_samples=int(sum(valid)),
                            candidate_features=len(columns), retained_features=int(model[0].get_support().sum()),
                            accuracy=float(accuracy_score(y[valid],pred)),
                            balanced_accuracy=float(balanced_accuracy_score(y[valid],pred)),
                            macro_F1=float(f1_score(y[valid],pred,average='macro',zero_division=0)),
                            weighted_F1=float(f1_score(y[valid],pred,average='weighted',zero_division=0)),
                            elapsed_seconds=round(time.monotonic()-start,2))
                        tmp = checkpoint.with_suffix('.tmp'); tmp.write_text(json.dumps(score,indent=2)+'\n'); tmp.replace(checkpoint)
                        print(f"PASS: macro F1={score['macro_F1']:.4f}; {score['elapsed_seconds']} seconds",flush=True)
                    config_scores.append(score); all_scores.append(score)
                summary = dict(dataset=dataset, model=family, configuration=config_id,
                               candidate_features=len(columns), folds=5)
                for metric in ['accuracy','balanced_accuracy','macro_F1','weighted_F1']:
                    v = [r[metric] for r in config_scores]
                    summary[f'mean_{metric}'] = float(np.mean(v))
                    summary[f'SD_{metric}'] = float(np.std(v,ddof=1))
                summaries.append(summary); dataset_summaries.append(summary)
            for family in ['logistic','xgboost']:
                candidates = [s for s in dataset_summaries if s['model']==family]
                selections.append(max(candidates, key=lambda s:s['mean_macro_F1']))
            save_table(out/'CV_fold_scores.tsv',all_scores)
            save_table(out/'CV_configuration_summary.tsv',summaries)
            save_table(out/'CV_selected_configurations.tsv',selections)
            del data
        del X
    assert len(all_scores)==120 and len(summaries)==24 and len(selections)==12
    print('\nTRAINING-ONLY CV CHECKS PASSED: 120 fits; 24 configurations; 12 within-model selections.',flush=True)
    print('No held-out genotype values decoded and no test predictions generated.')
    print('Scores describe tuning CV; they are not independent final test performance.')
    print(f'Saved: {out}')

if __name__ == '__main__': main()
