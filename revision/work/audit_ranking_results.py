"""Verify ranking checkpoints/lists and independently recompute stability."""
import csv
import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path
import statistics
import numpy as np

BASE=Path(__file__).resolve().parents[1]/'outputs/Matched_Markers_2026_12_03_v2/ranking_controls/stability'


def read(path):
    with path.open(newline='') as f:return list(csv.DictReader(f,delimiter='\t'))


def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(8388608),b''):h.update(block)
    return h.hexdigest()


def main():
    complete=json.loads((BASE/'STABILITY_COMPLETE.json').read_text())
    assert complete['panels']==270 and complete['fit_references']==1350
    assert complete['policy_sha256']==sha(BASE/'policy.json')
    for name,digest in complete['outputs'].items():assert sha(BASE/name)==digest
    arrays={}
    expected_explanation=[r['IID'] for r in read(BASE.parent/'explanation_panel.tsv')]
    checkpoints=list((BASE/'fits').glob('*.complete.json'))
    assert len(checkpoints)==complete['unique_fit_checkpoints']==1150
    for checkpoint in checkpoints:
        saved=json.loads(checkpoint.read_text())
        assert saved['policy_sha256']==complete['policy_sha256']
        for name,digest in saved['files'].items():assert sha(BASE/'fits'/name)==digest
        prefix=checkpoint.name.removesuffix('.complete.json')
        with np.load(BASE/'fits'/(prefix+'.npz'),allow_pickle=False) as a:
            assert a['explanation_IID'].tolist()==expected_explanation
            assert np.allclose(a['global_importance'],a['mean_abs_SHAP_by_class'].mean(axis=0),rtol=0,atol=1e-14)
            arrays[prefix]={'variant':(a['variant_ID'].tolist(),a['global_importance'].copy()),
                            'LD_group':(a['LD_group'].tolist(),a['group_importance'].copy())}
    print('PASS: all 1150 fit-checkpoint hashes and fixed explanation identities verified.',flush=True)
    plans=defaultdict(list)
    for r in read(BASE/'panel_variants.tsv'):plans[r['panel_id']].append(r['variant_ID'])
    signatures={pid:hashlib.sha256('\n'.join(ids).encode()).hexdigest() for pid,ids in plans.items()}
    lists=defaultdict(list)
    for r in read(BASE/'full_ranked_lists.tsv'):
        lists[(r['panel_id'],r['level'],int(r['top_k']),int(r['fold']))].append(r)
    results=read(BASE/'full_stability.tsv')
    summaries=defaultdict(list)
    for r in results:
        pid,level,k=r['panel_id'],r['level'],int(r['top_k'])
        selected=[]
        for fold in range(1,6):
            names,values=arrays[signatures[pid]+f'_fold{fold}'][level]
            expected=sorted((i for i,v in enumerate(values) if v>0),key=lambda i:(-values[i],names[i]))[:k]
            saved=lists[(pid,level,k,fold)]
            assert [int(s['rank']) for s in saved]==list(range(1,len(expected)+1))
            assert [s['identifier'] for s in saved]==[names[i] for i in expected]
            assert all(abs(float(s['importance'])-values[i])<1e-12 for s,i in zip(saved,expected))
            selected.append(set(names[i] for i in expected))
        universe=int(r['eligible_universe'])
        assert universe==len(names)
        jac=[len(a&b)/len(a|b) for a,b in itertools.combinations(selected,2) if a|b]
        assert abs(float(r['mean_Jaccard'])-statistics.mean(jac))<1e-12
        binary=np.array([[name in s for name in names] for s in selected],dtype=float)
        p=binary.mean()
        if 0<p<1:
            independent=1-binary.var(axis=0,ddof=1).mean()/(p*(1-p))
            assert abs(float(r['Nogueira_stability'])-independent)<1e-12
        else:assert r['Nogueira_stability']==''
        assert int(r['selected_min'])==min(map(len,selected))
        assert int(r['selected_max'])==max(map(len,selected))
        assert int(r['recurring_all_five'])==len(set.intersection(*selected))
        assert int(r['selected_any_fold'])==len(set.union(*selected))
        summaries[(r['regime'],r['inventory'],level,k)].append(r)
    output=[]
    for (regime,inventory,level,k),rs in summaries.items():
        # Some small LD-group universes cannot support a specified k; record n.
        record=dict(regime=regime,inventory=inventory,level=level,top_k=k,eligible_panels=len(rs),
            unique_marker_panels=len({signatures[r['panel_id']] for r in rs}),
            mean_Jaccard=statistics.mean(float(r['mean_Jaccard']) for r in rs),
            mean_Nogueira=statistics.mean(float(r['Nogueira_stability']) for r in rs if r['Nogueira_stability']!=''),
            min_actual_selected=min(int(r['selected_min']) for r in rs),
            max_actual_selected=max(int(r['selected_max']) for r in rs),
            min_universe=min(int(r['eligible_universe']) for r in rs),max_universe=max(int(r['eligible_universe']) for r in rs))
        output.append(record)
    with (BASE/'verified_summary.tsv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(output[0]),delimiter='\t');w.writeheader();w.writerows(output)
    report=dict(verified_fit_checkpoints=1150,verified_panel_references=270,verified_stability_rows=len(results),
        verified_ranked_list_groups=len(lists),summary_file='verified_summary.tsv',
        limitation='Descriptive within-panel fold stability. Fold training sets overlap; panel draws overlap and can duplicate. No independent-cohort or independent-fold confidence claims.')
    (BASE/'VERIFICATION.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
    print(json.dumps([r for r in output if r['level']=='variant' and r['top_k']==50],indent=2))


if __name__=='__main__':main()
