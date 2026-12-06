"""Reserve a fixed SHAP panel and derive fitting-fold-only LD controls.

Default validates inputs and writes the reserve/LD command plan. --execute runs
15 fold-specific pruning jobs and one reference LD report, then audits counts.
No classifiers are fitted and held-out test dosages are never decoded.
"""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess
import numpy as np
from brca_matched_markers import rows, sha, require, write_tsv, put_json

CLASSES=['AFR','AMR','EAS','EUR','SAS']
QUOTAS={'BRCA1':579,'BRCA2':298}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--project',required=True,type=Path)
    ap.add_argument('--analysis',required=True,type=Path)
    ap.add_argument('--execute',action='store_true')
    args=ap.parse_args()
    project,base=args.project.resolve(),args.analysis.resolve()
    out=base/'ranking_controls';out.mkdir(exist_ok=True)
    require(project!=base and project not in base.parents,'Outputs must be outside original project')
    original=json.loads((base/'protocol.json').read_text())
    for name,digest in original['sources'].items():
        require(sha(project/name)==digest,'Input changed: '+name)
    assignments=rows(project/'metadata/ML/splits/sample_split_assignments.tsv')
    train=[r for r in assignments if r['PARTITION']=='train']
    test=[r for r in assignments if r['PARTITION']=='test']
    require(len(train)==2002 and len(test)==501,'Split sizes')
    lookup={r['IID']:r for r in assignments}
    require(len(lookup)==2503,'Sample uniqueness')
    families=defaultdict(list)
    for r in train:families[r['FAMILY_GROUP']].append(r)
    require(set(families).isdisjoint(r['FAMILY_GROUP'] for r in test),'Family leakage')
    for members in families.values():
        require(len({r['SUPERPOP'] for r in members})==1,'Family crosses populations')
        require(len({r['TRAINING_VALIDATION_FOLD'] for r in members})==1,'Family crosses folds')
    rng=random.Random(20261205)
    reserved_groups=set();explain=[]
    for pop in CLASSES:
        available=sorted(g for g,rs in families.items() if rs[0]['SUPERPOP']==pop)
        require(len(available)>=20,'Insufficient families to reserve explanation panel')
        for g in sorted(rng.sample(available,20)):
            reserved_groups.add(g)
            member=rng.choice(sorted(families[g],key=lambda r:r['IID']))
            explain.append(dict(IID=member['IID'],FID=member['FID'],SUPERPOP=pop,FAMILY_GROUP=g))
    require(len(explain)==100 and len({r['IID'] for r in explain})==100,'Explanation sample count')
    active=[r for r in train if r['FAMILY_GROUP'] not in reserved_groups]
    reserved=[r for r in train if r['FAMILY_GROUP'] in reserved_groups]
    require({r['FAMILY_GROUP'] for r in active}.isdisjoint(reserved_groups),'Reserve leakage')
    features=rows(project/'analysis/ML/genotypes/combined_flank1Mb_ALT.features.tsv')
    require(len(features)==20943,'Variant count')
    ids,matrix=[],[]
    with (project/'analysis/ML/genotypes/combined_flank1Mb_ALT.raw').open() as f:
        require(next(f).split()[6:]==[r['raw_column'] for r in features],'Feature order')
        seen=set()
        for line in f:
            fid,iid,_=line.split(None,2)
            require(iid in lookup and iid not in seen and fid==lookup[iid]['FID'],'Genotype identity')
            seen.add(iid)
            if lookup[iid]['PARTITION']=='test':continue
            x=np.asarray(line.split()[6:],dtype=np.float32)
            require(len(x)==20943 and np.isfinite(x).all() and np.isin(x,[0,1,2]).all(),'Dosage validity')
            ids.append(iid);matrix.append(x)
    require(len(seen)==2503 and len(ids)==2002,'Sample coverage')
    X=np.stack(matrix);del matrix
    is_active=np.array([lookup[i]['FAMILY_GROUP'] not in reserved_groups for i in ids])
    folds=np.array([int(lookup[i]['TRAINING_VALIDATION_FOLD']) for i in ids])
    common=np.ones(20943,dtype=bool)
    fold_counts=[]
    for fold in range(1,6):
        fitting=is_active & (folds!=fold)
        validation=is_active & (folds==fold)
        require({lookup[i]['SUPERPOP'] for i,k in zip(ids,fitting) if k}==set(CLASSES),'Fitting classes')
        require({lookup[i]['SUPERPOP'] for i,k in zip(ids,validation) if k}==set(CLASSES),'Validation classes')
        common &= X[fitting].max(axis=0)>X[fitting].min(axis=0)
        selected=[lookup[i] for i,k in zip(ids,fitting) if k]
        require({r['FAMILY_GROUP'] for r in selected}.isdisjoint(reserved_groups),'Explanation family in fit')
        write_tsv(out/f'fold{fold}_fitting_keep.tsv',[{'#FID':r['FID'],'IID':r['IID']} for r in selected])
        fold_counts.append(dict(fold=fold,fitting_samples=len(selected),validation_samples=int(validation.sum())))
    write_tsv(out/'explanation_panel.tsv',explain)
    write_tsv(out/'reserved_family_members.tsv',reserved)
    write_tsv(out/'active_training_assignments.tsv',active)
    write_tsv(out/'active_training_keep.tsv',[{'#FID':r['FID'],'IID':r['IID']} for r in active])
    psam=rows(project/'analysis/PCA/combined_flank1Mb.psam')
    psam_lookup={r['IID']:r for r in psam}
    require(all(psam_lookup[r['IID']].get(c,'0') in ['0','','NA','-9'] for r in train for c in ['PAT','MAT']),
            'Resolve nonfounder handling explicitly')
    pools={kind:[r for r,ok in zip(features,common) if ok and
        (kind=='extended' or (r['within_gene_boundaries']=='1')==(kind=='gene'))]
        for kind in ['gene','extended','flank_only']}
    policy=dict(script_sha256=sha(Path(__file__)),helper_sha256=sha(Path(__file__).with_name('brca_matched_markers.py')),
        original_protocol_sha256=sha(base/'protocol.json'),reserve_seed=20261205,
        explanation='100 fixed participants: one from each of 20 randomly selected training family groups per super-population. All members of selected groups excluded from every fitting fold and all LD estimation.',
        reserved_family_groups=100,reserved_participants=len(reserved),active_participants=len(active),fold_counts=fold_counts,
        eligibility='Original full-cohort-filtered fixed inventory, restricted to variants polymorphic in all five nonreserved fitting partitions. No further MAF ascertainment; no held-out test dosage decoded.',
        pruning='500kb, one-variant step, r2=.2, indep-order2; separately per inventory per fitting fold. Common retained pool is intersection of all five prune.in lists, ensuring a fixed candidate universe.',
        matching='Within each branch use largest common fraction of original 579:298 locus quotas feasible across all three inventories; floors; 30 fixed random panels per inventory. Matched LD and unpruned branches may have different panel sizes and must not be compared as a pure LD effect.',
        model='Frozen XGBoost depth3,250trees,learning_rate.05,subsample1,colsample1,lambda1,seed20261009; no retuning or test-based panel selection.',
        ranking='Exact native TreeSHAP, raw class margins, same 100 explanation participants, average absolute contributions across participants/classes, bias excluded; model training-cover references still vary.',
        thresholds='Prespecified top5,10,20,50 where k<candidate universe. Positive-SHAP variants only; report actual selected sizes. No padding of zero-importance features.',
        overlap='Jaccard and Nogueira chance-adjusted descriptive stability within each fixed panel. Never calculate variant-list overlap between disjoint regional panels; five fitting sets overlap, so no independent-repeat inference.',
        LD_groups='Descriptive reference connected components of training-active pooled r2>=.8 within1Mb, computed without reserved explanation or test participants. Components may span chains of pairs and are not experimentally defined blocks; singleton variants retained.',
        outstanding='Initial full-cohort ascertainment remains. Pooled LD is not ancestry-specific; longer-range correlations remain possible. Independent cohorts and repeat outer participant splits remain outstanding.',
        explanation_panel_sha256=sha(out/'explanation_panel.tsv'),active_assignments_sha256=sha(out/'active_training_assignments.tsv'))
    p=out/'policy.json'
    if p.exists():require(json.loads(p.read_text())==policy,'Ranking protocol differs; do not reuse output')
    else:put_json(p,policy)
    commands=[]
    for kind,rs in pools.items():
        extract=out/f'{kind}_eligible.txt';extract.write_text(''.join(r['variant_ID']+'\n' for r in rs))
        for fold in range(1,6):
            prefix=out/f'{kind}_fold{fold}'
            command=['plink2','--pfile',str(project/'analysis/PCA/combined_flank1Mb'),
                '--keep',str(out/f'fold{fold}_fitting_keep.tsv'),'--extract',str(extract),
                '--indep-pairwise','500kb','1','.2','--indep-order','2','--threads','4','--memory','8000','--out',str(prefix)]
            commands.append((f'{kind}_fold{fold}',command))
    reference_command=['plink2','--pfile',str(project/'analysis/PCA/combined_flank1Mb'),
        '--keep',str(out/'active_training_keep.tsv'),'--extract',str(out/'extended_eligible.txt'),
        '--r2-unphased','--ld-window','999999','--ld-window-kb','1000','--ld-window-r2','.8',
        '--threads','4','--memory','8000','--out',str(out/'reference_LD')]
    commands.append(('reference_LD',reference_command))
    put_json(out/'planned_jobs.json',dict(policy_sha256=sha(p),jobs=[dict(name=n,arguments=c) for n,c in commands]))
    print(f'PASS: fixed explanation panel=100; reserved family members={len(reserved)}; active development participants={len(active)}.',flush=True)
    print('PASS: no held-out test dosages decoded; explanation families excluded from all fitting and LD partitions.',flush=True)
    if not args.execute:
        print('PREPARATION COMPLETE: 16 PLINK jobs planned; no LD jobs or model fits executed.',flush=True)
        return
    version=subprocess.check_output(['plink2','--version'],text=True).strip()
    require('v2.0.0-a.6.9' in version,'Unexpected PLINK version')
    for name,command in commands:
        checkpoint=out/(name+'.job.json')
        if checkpoint.exists():
            saved=json.loads(checkpoint.read_text())
            require(saved['policy_sha256']==sha(p),'LD checkpoint policy changed')
            for filename,digest in saved['files'].items():require(sha(out/filename)==digest,'LD checkpoint changed')
            print('RESUME:',name,flush=True);continue
        print('RUNNING:',name,flush=True)
        result=subprocess.run(command,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        (out/(name+'.console.txt')).write_text(result.stdout)
        if result.returncode:
            print(result.stdout,flush=True);raise RuntimeError('PLINK failed: '+name)
        outputs=[out/(name+'.log')]
        if name=='reference_LD':
            outputs.append(out/'reference_LD.vcor')
            require(outputs[-1].exists(),'Expected PLINK vcor report not found')
        else:outputs += [out/(name+'.prune.in'),out/(name+'.prune.out')]
        put_json(checkpoint,dict(policy_sha256=sha(p),files={f.name:sha(f) for f in outputs}))
    retained=[];counts=[]
    for kind,rs in pools.items():
        eligible={r['variant_ID'] for r in rs};common_ids=set(eligible)
        for fold in range(1,6):
            keep=(out/f'{kind}_fold{fold}.prune.in').read_text().split()
            remove=(out/f'{kind}_fold{fold}.prune.out').read_text().split()
            require(len(keep)==len(set(keep)) and len(remove)==len(set(remove)),'Duplicate pruning IDs')
            require(set(keep).isdisjoint(remove) and set(keep)|set(remove)==eligible,'Pruning universe mismatch')
            common_ids &= set(keep)
        for r in rs:
            if r['variant_ID'] in common_ids:retained.append(dict(inventory=kind,variant_ID=r['variant_ID'],locus=r['gene_region']))
        for locus in QUOTAS:
            counts.append(dict(inventory=kind,locus=locus,unpruned_eligible=sum(r['gene_region']==locus for r in rs),
                retained_all_five_folds=sum(r['gene_region']==locus and r['variant_ID'] in common_ids for r in rs)))
    scale=min([1.]+[r['retained_all_five_folds']/QUOTAS[r['locus']] for r in counts])
    quota={l:math.floor(n*scale) for l,n in QUOTAS.items()}
    require(min(quota.values())>0,'Too few common LD representatives; protocol needs review')
    write_tsv(out/'common_LD_retained_variants.tsv',retained)
    write_tsv(out/'common_LD_counts.tsv',counts)
    report=dict(status='ranking-input preparation complete; no classifier fits',policy_sha256=sha(p),
        counts=counts,LD_matched_quotas=quota,LD_matched_total=sum(quota.values()),
        feasible_LD_top_k=[k for k in [5,10,20,50] if k<sum(quota.values())],
        outputs_sha256={f:sha(out/f) for f in ['common_LD_counts.tsv','common_LD_retained_variants.tsv','reference_LD.vcor']})
    put_json(out/'PREPARATION_COMPLETE.json',report)
    print(json.dumps(report,indent=2),flush=True)
    print('RANKING INPUTS READY. No model fits or SHAP rankings have been generated.',flush=True)


if __name__=='__main__':main()
