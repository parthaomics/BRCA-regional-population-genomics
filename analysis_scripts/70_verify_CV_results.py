import argparse, csv, hashlib, json, math, statistics
from pathlib import Path

def read(p):
    with p.open() as f: return list(csv.DictReader(f,delimiter='\t'))
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()
def close(a,b):
    assert math.isclose(float(a),float(b),rel_tol=1e-12,abs_tol=1e-12),(a,b)

ap=argparse.ArgumentParser()
ap.add_argument('--project',default='/mnt/c/BRCA_October26')
ap.add_argument('--out',default=None)
args=ap.parse_args(); p=Path(args.project)
base=p/'analysis/ML/training_CV'
out=Path(args.out) if args.out else base/'verified';out.mkdir(parents=True,exist_ok=True)
policy=json.loads((base/'CV_policy.json').read_text())
for filename,digest in policy['sources'].items():
    # WSL paths also resolve for host-side read-only verification.
    local=Path('C:/'+filename[len('/mnt/c/'):]) if filename.startswith('/mnt/c/') and p.drive else Path(filename)
    assert sha(local)==digest,f'Source changed: {filename}'
assign=read(p/'metadata/ML/splits/sample_split_assignments.tsv')
train=[r for r in assign if r['PARTITION']=='train'];test=[r for r in assign if r['PARTITION']=='test']
assert len(train)==2002 and len(test)==501
assert {r['FAMILY_GROUP'] for r in train}.isdisjoint({r['FAMILY_GROUP'] for r in test})
fold_counts={}
for fold in range(1,6):
    valid=[r for r in train if int(r['TRAINING_VALIDATION_FOLD'])==fold]
    fit=[r for r in train if int(r['TRAINING_VALIDATION_FOLD'])!=fold]
    assert {r['FAMILY_GROUP'] for r in valid}.isdisjoint({r['FAMILY_GROUP'] for r in fit})
    fold_counts[fold]=(len(fit),len(valid))
scores=read(base/'CV_fold_scores.tsv'); summaries=read(base/'CV_configuration_summary.tsv')
selected=read(base/'CV_selected_configurations.tsv')
assert len(scores)==120 and len(summaries)==24 and len(selected)==12
config_order=[r[0] for r in policy['configs']]
configs={r[0]:(r[1],r[2]) for r in policy['configs']}
expected={'combined_gene':877,'BRCA1_gene':579,'BRCA2_gene':298,
          'combined_flank1Mb':20943,'BRCA1_flank1Mb':9954,'BRCA2_flank1Mb':10989}
metrics=['accuracy','balanced_accuracy','macro_F1','weighted_F1']
keys=set()
for r in scores:
    key=(r['dataset'],r['configuration'],int(r['fold']))
    assert key not in keys;keys.add(key)
    assert r['model']==configs[r['configuration']][0]
    assert int(r['candidate_features'])==expected[r['dataset']]
    assert (int(r['fitting_samples']),int(r['validation_samples']))==fold_counts[key[2]]
    assert 0<int(r['retained_features'])<=int(r['candidate_features'])
    ck=json.loads((base/'checkpoints'/f'{key[0]}_{key[1]}_fold{key[2]}.json').read_text())
    for col,value in r.items():
        if isinstance(ck[col],(int,float)):close(value,ck[col])
        else:assert value==ck[col]
    for metric in metrics:assert 0<=float(r[metric])<=1
assert keys=={(d,c,f) for d in expected for c in configs for f in range(1,6)}
summary_map={}
for r in summaries:
    k=(r['dataset'],r['configuration']);assert k not in summary_map;summary_map[k]=r
    source=[s for s in scores if (s['dataset'],s['configuration'])==k]
    assert len(source)==5 and int(r['folds'])==5
    for metric in metrics:
        values=[float(s[metric]) for s in source]
        close(r['mean_'+metric],statistics.mean(values))
        close(r['SD_'+metric],statistics.stdev(values))
selection_keys=set();frozen=[]
for r in selected:
    k=(r['dataset'],r['model']);assert k not in selection_keys;selection_keys.add(k)
    candidates=[summary_map[(k[0],c)] for c in config_order if configs[c][0]==k[1]]
    winner=max(candidates,key=lambda s:float(s['mean_macro_F1']))
    assert r==winner
    frozen.append({'dataset':k[0],'model':k[1],'configuration':r['configuration'],
                   'parameters':configs[r['configuration']][1]})
assert selection_keys=={(d,m) for d in expected for m in ['logistic','xgboost']}
lock={'selected_configurations':frozen,'CV_policy_sha256':sha(base/'CV_policy.json'),
      'selection_table_sha256':sha(base/'CV_selected_configurations.tsv'),
      'evaluation_policy':'Evaluate every frozen configuration; do not choose an alternative based on held-out performance.',
      'training_participants':2002,'held_out_participants':501}
target=out/'frozen_model_selections.json';text=json.dumps(lock,sort_keys=True,indent=2)+'\n'
if target.exists():assert target.read_text()==text,'Existing frozen selection differs'
target.write_text(text)
def spec(name,data):
    headers=list(data[0]); converted=[]
    for row in data:
        values=[]
        for h in headers:
            v=row[h]
            if h not in ['dataset','model','configuration']:
                v=float(v);v=int(v) if h in ['fold','folds','fitting_samples','validation_samples','candidate_features','retained_features'] else v
            values.append(v)
        converted.append(values)
    return dict(name=name,headers=headers,rows=converted)
payload=[spec('Selected settings',selected),spec('All configurations',summaries),spec('Fold scores',scores)]
(out/'workbook_data.json').write_text(json.dumps(payload,indent=2)+'\n')
print('PASS: 120 checkpoint records, 24 summaries and 12 selections reconciled.')
print('PASS: fold means, sample SDs, participant counts and family boundaries verified.')
print('CV metrics reconciled to saved checkpoints; predictions were not regenerated.')
print('No held-out evaluation performed. Frozen settings saved.')
for r in selected:print(r['dataset'],r['model'],r['configuration'],f"macro F1={float(r['mean_macro_F1']):.4f}")
print(f'Output: {out}')
