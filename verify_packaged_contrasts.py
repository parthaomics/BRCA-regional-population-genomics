"""Portable targeted recalculation of principal paired contrasts; no fitting."""
from pathlib import Path
import argparse,csv,json
import numpy as np
def main():
    a=argparse.ArgumentParser();a.add_argument('--package',type=Path,default=Path(__file__).resolve().parent);args=a.parse_args();p=args.package
    b=p/'revision/outputs/Matched_Markers_2026_12_03_v2/training_ascertainment/sensitivity'
    z=np.load(b/'verification_bootstrap/distributions.npz');w=z['family_group_weights'];ids=list(map(str,z['family_group_ids']));ix={g:i for i,g in enumerate(ids)}
    assert w.shape==(10000,365)
    def rows(path):
        with path.open(newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
    expected=rows(b/'verification_bootstrap/paired_interval_contrasts.tsv');classes=['AFR','AMR','EAS','EUR','SAS']
    def metrics(cm):
        tp=np.diagonal(cm,axis1=-2,axis2=-1);den=cm.sum(axis=-1)+cm.sum(axis=-2)
        return np.stack([tp.sum(axis=-1)/cm.sum(axis=(-2,-1)),np.divide(2*tp,den,out=np.zeros_like(tp,dtype=float),where=den!=0).mean(axis=-1)],axis=-1)
    out=[]
    for mode in ['original','training_only']:
        for model in ['logistic','xgboost']:
            points=[];draws=[]
            for scope in ['gene','flank1Mb']:
                if mode=='original':path=p/'reference_results/analysis/ML/heldout/predictions'/f'combined_{scope}_{model}.tsv'
                else:path=b/'fits'/f'combined_{scope}_heldout_{model}_predictions.tsv'
                rr=rows(path);assert len(rr)==501 and len({r['IID'] for r in rr})==501
                cm=np.zeros((365,5,5),dtype=int)
                for r in rr:
                    truth=r.get('true_superpopulation',r.get('true_label'));pred=r.get('predicted_superpopulation',r.get('predicted_label'))
                    cm[ix[r['FAMILY_GROUP']],classes.index(truth),classes.index(pred)]+=1
                points.append(metrics(cm.sum(axis=0)));draws.append(metrics((w@cm.reshape(365,25)).reshape(10000,5,5)))
            delta=points[1]-points[0];d=draws[1]-draws[0]
            for j,metric in enumerate(['accuracy','macro_F1']):
                ci=np.quantile(d[:,j],[.025,.975],method='linear')
                # Match naming from the stored record without making assumptions about its prefix.
                candidates=[r for r in expected if r['dataset']=='combined' and r['model']==model and r['metric']==metric and ('extended minus gene' in r['comparison'])]
                matches=[r for r in candidates if np.allclose([delta[j],*ci],[float(r[k]) for k in ['difference','CI95_lower','CI95_upper']],atol=1e-13,rtol=0)]
                assert len(matches)==1,(mode,model,metric,candidates)
                out.append(dict(analysis=mode,model=model,metric=metric,difference=float(delta[j]),lower=float(ci[0]),upper=float(ci[1]),stored_comparison=matches[0]['comparison']))
    report=dict(status='passed',contrasts=out,bootstrap_resamples=10000,shared_family_weights=True,scope='Recomputed from packaged participant predictions and saved bootstrap weights; no model refitting and no independent reviewer audit.')
    print(json.dumps(report,indent=2))
    (p/'principal_contrasts_check.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':main()
