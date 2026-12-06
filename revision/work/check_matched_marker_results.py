"""Verify saved predictions and summarise the completed count-matched run."""
import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path
import statistics

BASE = Path(__file__).resolve().parents[1] / 'outputs/Matched_Markers_2026_12_03_v2'


def rows(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def metrics(predictions):
    labels = ['AFR', 'AMR', 'EAS', 'EUR', 'SAS']
    correct = sum(r['true_label'] == r['predicted_label'] for r in predictions)
    f1 = []
    for label in labels:
        tp = sum(r['true_label'] == r['predicted_label'] == label for r in predictions)
        fp = sum(r['predicted_label'] == label and r['true_label'] != label for r in predictions)
        fn = sum(r['true_label'] == label and r['predicted_label'] != label for r in predictions)
        f1.append(2*tp / (2*tp+fp+fn))
    return correct / len(predictions), statistics.mean(f1)


data = rows(BASE / 'full_run/metrics.tsv')
assert len(data) == 122
assert len({(r['panel_id'], r['model']) for r in data}) == 122
reference = None
grouped = defaultdict(list)
for r in data:
    path = BASE / 'full_run' / f"{r['panel_id']}_{r['model']}_predictions.tsv"
    assert hashlib.sha256(path.read_bytes()).hexdigest() == r['predictions_sha256']
    predictions = rows(path)
    assert len(predictions) == 501
    identities = [(p['IID'], p['FAMILY_GROUP'], p['true_label']) for p in predictions]
    assert len({p[0] for p in identities}) == 501
    if reference is None:
        reference = identities
    assert identities == reference
    for p in predictions:
        probs = [float(p['prob_'+c]) for c in ['AFR', 'AMR', 'EAS', 'EUR', 'SAS']]
        assert all(0 <= v <= 1 for v in probs) and abs(sum(probs)-1) < 1e-5
        assert p['predicted_label'] == ['AFR', 'AMR', 'EAS', 'EUR', 'SAS'][max(range(5), key=probs.__getitem__)]
    accuracy, macro = metrics(predictions)
    assert abs(accuracy-float(r['accuracy'])) < 1e-12
    assert abs(macro-float(r['macro_F1'])) < 1e-12
    assert int(r['candidate_features']) == int(r['retained_features']) == 877
    grouped[r['panel_type'], r['model']].append(r)
baseline = {r['model']: r for r in data if r['panel_type'] == 'gene'}
summary = []
for (kind, model), records in sorted(grouped.items()):
    assert len(records) == (1 if kind == 'gene' else 30)
    result = dict(panel_type=kind, model=model, panels=len(records))
    for metric in ['accuracy', 'macro_F1', 'training_MAF_mean']:
        values = [float(r[metric]) for r in records]
        result[metric] = dict(mean=statistics.mean(values), minimum=min(values), maximum=max(values))
        if metric != 'training_MAF_mean':
            b = float(baseline[model][metric])
            result[metric].update(mean_difference_from_gene=statistics.mean(values)-b,
                                 panels_above_gene=sum(v > b+1e-12 for v in values),
                                 panels_equal_gene=sum(abs(v-b) <= 1e-12 for v in values))
    summary.append(result)
report = dict(verified_fits=122, test_participants=501, candidate_and_retained_features=877,
              checks='All prediction hashes, participant/family/label orderings, probabilities, accuracy and macro F1 verified.',
              interpretation='Ranges describe variation among sampled panels; not confidence intervals. LD, MAF distributions, participant-split uncertainty and ranking reproducibility are not controlled by this comparison.',
              summary=summary)
(BASE / 'verified_summary.json').write_text(json.dumps(report, indent=2)+'\n')
print(json.dumps(report, indent=2))
