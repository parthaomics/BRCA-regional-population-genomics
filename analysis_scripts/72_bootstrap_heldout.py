"""Stratified family-group percentile bootstrap of frozen held-out predictions."""
import os
for n in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[n]='4'
import argparse,csv,hashlib,json
from pathlib import Path
import numpy as np

def read(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()
def write(path,data):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),delimiter='\t');w.writeheader();w.writerows(data)
def measures(cm):
    cm=np.asarray(cm,dtype=float)
    tp=np.diagonal(cm,axis1=-2,axis2=-1);support=cm.sum(axis=-1);predicted=cm.sum(axis=-2)
    assert (support>0).all()
    precision=np.divide(tp,predicted,out=np.zeros_like(tp),where=predicted!=0)
    recall=tp/support
    f1=np.divide(2*precision*recall,precision+recall,out=np.zeros_like(tp),where=(precision+recall)!=0)
    total=support.sum(axis=-1)
    return np.stack([tp.sum(axis=-1)/total,recall.mean(axis=-1),f1.mean(axis=-1),
                     (f1*support).sum(axis=-1)/total],axis=-1)

ap=argparse.ArgumentParser();ap.add_argument('--project',default='/mnt/c/BRCA_October26');ap.add_argument('--out',default=None)
args=ap.parse_args();p=Path(args.project);base=p/'analysis/ML/heldout'
out=Path(args.out) if args.out else base/'bootstrap';out.mkdir(parents=True,exist_ok=True)
complete=json.loads((base/'EVALUATION_COMPLETE.json').read_text())
assert complete['models']==12 and complete['predictions_per_model']==501
assert sha(base/'evaluation_policy.json')==complete['policy_sha256']
for filename,digest in complete['output_sha256'].items():assert sha(base/filename)==digest,f'Changed evaluation file: {filename}'
split_path=p/'metadata/ML/splits/sample_split_assignments.tsv'
test={r['IID']:r for r in read(split_path) if r['PARTITION']=='test'};assert len(test)==501
classes=['AFR','AMR','EAS','EUR','SAS'];metrics=['accuracy','balanced_accuracy','macro_F1','weighted_F1']
groups=sorted({r['FAMILY_GROUP'] for r in test.values()});assert len(groups)==365
group_index={g:j for j,g in enumerate(groups)};group_pop={}
for r in test.values():
    g=r['FAMILY_GROUP']
    if g in group_pop:assert group_pop[g]==r['SUPERPOP'],'Group crosses strata'
    group_pop[g]=r['SUPERPOP']
seed=20261011;replicates=10000;rng=np.random.default_rng(seed)
weights=np.zeros((replicates,len(groups)),dtype=np.int32)
for pop in classes:
    index=np.array([group_index[g] for g in groups if group_pop[g]==pop])
    weights[:,index]=rng.multinomial(len(index),np.ones(len(index))/len(index),size=replicates)
    assert (weights[:,index].sum(axis=1)==len(index)).all()
model_rows=read(base/'heldout_model_metrics.tsv');assert len(model_rows)==12
intervals=[];distributions={};points={};prediction_hashes={}
confusion=read(base/'heldout_confusion_matrices.tsv');population=read(base/'heldout_population_metrics.tsv')
for row in model_rows:
    dataset,model=row['dataset'],row['model'];key=(dataset,model)
    assert key not in distributions
    file=base/'predictions'/f'{dataset}_{model}.tsv';saved=read(file);prediction_hashes[file.name]=sha(file)
    assert len(saved)==501 and {r['IID'] for r in saved}==set(test)
    group_cm=np.zeros((len(groups),5,5),dtype=np.int32)
    for r in saved:
        s=test[r['IID']];assert r['FAMILY_GROUP']==s['FAMILY_GROUP'] and r['true_superpopulation']==s['SUPERPOP']
        probs=np.array([float(r['probability_'+c]) for c in classes])
        assert np.isfinite(probs).all() and (probs>=0).all() and np.isclose(probs.sum(),1,atol=1e-5)
        assert classes[int(probs.argmax())]==r['predicted_superpopulation']
        group_cm[group_index[s['FAMILY_GROUP']],classes.index(s['SUPERPOP']),classes.index(r['predicted_superpopulation'])]+=1
    cm=group_cm.sum(axis=0);point=measures(cm);points[key]=point
    for j,m in enumerate(metrics):assert np.isclose(point[j],float(row[m]),rtol=1e-12,atol=1e-12)
    existing=[r for r in confusion if (r['dataset'],r['model'])==key];assert len(existing)==25
    for r in existing:assert int(r['count'])==cm[classes.index(r['true_population']),classes.index(r['predicted_population'])]
    # Exactly the same group weights are used for all model comparisons.
    simulated=(weights@group_cm.reshape(len(groups),25)).reshape(replicates,5,5)
    distribution=measures(simulated);assert np.isfinite(distribution).all()
    distributions[key]=distribution
    for j,m in enumerate(metrics):
        low,high=np.quantile(distribution[:,j],[0.025,0.975],method='linear')
        intervals.append(dict(dataset=dataset,model=model,metric=m,estimate=float(point[j]),
            CI95_lower=float(low),CI95_upper=float(high),bootstrap_replicates=replicates))
    print(f'PASS: {dataset} {model}: 10000 stratified family-group bootstrap replicates',flush=True)
paired=[]
for dataset in dict.fromkeys(r['dataset'] for r in model_rows):
    difference=distributions[(dataset,'logistic')]-distributions[(dataset,'xgboost')]
    point=points[(dataset,'logistic')]-points[(dataset,'xgboost')]
    for j,m in enumerate(metrics):
        low,high=np.quantile(difference[:,j],[0.025,0.975],method='linear')
        paired.append(dict(dataset=dataset,metric=m,comparison='logistic minus XGBoost',
            difference=float(point[j]),CI95_lower=float(low),CI95_upper=float(high),
            bootstrap_replicates=replicates))
assert len(intervals)==48 and len(paired)==24
write(out/'heldout_metric_CIs.tsv',intervals);write(out/'paired_model_differences.tsv',paired)
np.savez_compressed(out/'bootstrap_metric_distributions.npz',**{
    d+'__'+m:dist for (d,m),dist in distributions.items()})
provenance=dict(seed=seed,replicates=replicates,bootstrap_unit='documented family group',
    stratification='super-population; draw original number of groups per stratum with replacement',
    groups=len(groups),participants=501,shared_weights_across_models=True,
    CI='95% percentile interval; numpy quantile method linear',
    comparison='paired differences; no hypothesis-test P values or multiple-testing claims',
    limitation='Conditional on the fixed training data, model settings and holdout split; does not cover model-training or split uncertainty. Bootstrap participant totals can vary because groups differ in size.',
    source_sha256=sha(base/'EVALUATION_COMPLETE.json'),split_sha256=sha(split_path),
    prediction_sha256=prediction_hashes,script_sha256=sha(Path(__file__)),numpy_version=np.__version__)
(out/'bootstrap_policy.json').write_text(json.dumps(provenance,indent=2)+'\n')
ci={(r['dataset'],r['model'],r['metric']):r for r in intervals}
summary=[]
for r in model_rows:
    s={k:r[k] for k in ['dataset','model','candidate_features']}
    s['candidate_features']=int(s['candidate_features'])
    for m in ['accuracy','macro_F1']:
        c=ci[(r['dataset'],r['model'],m)]
        s[m]=c['estimate'];s[m+'_CI95_lower']=c['CI95_lower'];s[m+'_CI95_upper']=c['CI95_upper']
    s['balanced_accuracy']=float(r['balanced_accuracy']);s['weighted_F1']=float(r['weighted_F1'])
    summary.append(s)
def spec(name,data):
    headers=list(data[0]);return dict(name=name,headers=headers,rows=[[r[h] for h in headers] for r in data])
for data in [population,confusion]:
    for r in data:
        for k in list(r):
            if k in ['precision','recall','F1']:r[k]=float(r[k])
            elif k in ['count','test_samples']:r[k]=int(r[k])
payload=[spec('Performance',summary),spec('Metric intervals',intervals),spec('Paired differences',paired),
         spec('Population metrics',population),spec('Confusion counts',confusion)]
(out/'workbook_data.json').write_text(json.dumps(payload,indent=2)+'\n')
print('\nBOOTSTRAP CHECKS PASSED: 48 metric intervals and 24 paired-difference intervals.')
print('No models refitted or settings changed. Intervals are conditional on this fixed training and holdout split.')
print(f'Output: {out}')
