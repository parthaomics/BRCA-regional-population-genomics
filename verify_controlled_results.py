"""Read packaged predictions and selected sets; independently recalculate internally."""
from pathlib import Path
from collections import defaultdict,Counter
import csv,itertools,json,math
ROOT=Path(__file__).resolve().parent
B=ROOT/'revision/outputs/Matched_Markers_2026_12_03_v2/repeated_controlled/models_and_rankings'
def rows(p):
    with p.open(newline='',encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter='\t'))
classes=['AFR','AMR','EAS','EUR','SAS'];cache={};n=0
for r in rows(B/'full_fit_metrics.tsv'):
    key=(r['repeat'],r['signature'],r['partition'],r['model'])
    if key not in cache:
        p=B/f"repeat{int(r['repeat']):02d}_fits"/f"{r['signature']}_{r['partition']}_{r['model']}_predictions.tsv"
        rr=rows(p);assert len(rr)==int(r['evaluation_samples'])
        assert len({x['IID'] for x in rr})==len(rr)
        acc=sum(x['true_label']==x['predicted_label'] for x in rr)/len(rr)
        f=[]
        for c in classes:
            tp=sum(x['true_label']==c and x['predicted_label']==c for x in rr)
            den=sum(x['true_label']==c for x in rr)+sum(x['predicted_label']==c for x in rr)
            f.append(2*tp/den if den else 0)
        cache[key]=(acc,sum(f)/5)
    for a,k in zip(cache[key],['accuracy','macro_F1']):assert math.isclose(a,float(r[k]),abs_tol=1e-12)
    n+=1
sets=defaultdict(lambda:defaultdict(set))
for r in rows(B/'full_ranked_lists.tsv'):
    assert float(r['importance'])>0
    sets[r['panel_id'],r['level'],r['cutoff']][int(r['fold'])].add(r['identifier'])
checks=0
for r in rows(B/'full_stability.tsv'):
    ss=[sets[r['panel_id'],r['level'],r['cutoff']][i] for i in range(1,6)]
    u=int(r['eligible_universe']);counts=Counter(x for s in ss for x in s)
    k=sum(map(len,ss))/5;p=k/u
    j=sum(len(a&b)/len(a|b) if a|b else 1 for a,b in itertools.combinations(ss,2))/10
    phi=1-sum(5/4*(v/5)*(1-v/5) for v in counts.values())/u/(p*(1-p)) if 0<p<1 else None
    assert math.isclose(j,float(r['mean_Jaccard']),abs_tol=1e-12)
    if r['Nogueira_stability']:assert phi is not None and math.isclose(phi,float(r['Nogueira_stability']),abs_tol=1e-12)
    assert len(set.intersection(*ss))==int(r['recurring_all_five'])
    checks+=1
result=dict(status='passed',fit_references=n,unique_prediction_files=len(cache),stability_conditions=checks,
    scope='Internal numerical recalculation from packaged predictions and ranked identifiers. Does not rerun fitting, SHAP, bootstrap intervals or raw genotypes; not independent reviewer verification.')
(ROOT/'targeted_internal_verification.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
