"""Freeze ten controlled outer/inner splits and recompute training-only LD.

plan writes assignments only. --execute additionally loads pre-MAF genotypes,
intersects fitting-only eligibility, merges regional PGENs, runs160 LD jobs,
and chooses common locus quotas across all repeats. No classifiers fitted.
"""
import argparse
from collections import defaultdict
import json
import math
from pathlib import Path
import subprocess
import numpy as np
from brca_matched_markers import rows,sha,require,write_tsv,put_json
from run_training_ascertainment import eligibility
from run_repeated_splits import allocate

CLASSES=['AFR','AMR','EAS','EUR','SAS']
QUOTAS={'BRCA1':579,'BRCA2':298}
OUTER_SEEDS=list(range(20261210,20261220))


def load_exports(prep,cohort):
    """Explicit ALT-coded byte matrix; 255 denotes missing. No filtering here."""
    features=[];by_locus={}
    for locus in ['BRCA1','BRCA2']:
        manifest=json.loads((prep/f'{locus}_export_complete.json').read_text())
        for filename,digest in manifest['outputs_sha256'].items():require(sha(prep/filename)==digest,'Export changed: '+filename)
        by_locus[locus]=rows(prep/f'{locus}_features.tsv');features.extend(by_locus[locus])
    require(len(features)==99141 and len({r['variant_ID'] for r in features})==99141,'Candidate identity/count')
    sample_index={r['IID']:i for i,r in enumerate(cohort)}
    require(len(sample_index)==len(cohort)==2503,'Cohort identities')
    lookup={r['IID']:r for r in cohort}
    X=np.empty((2503,len(features)),dtype=np.uint8);offset=0
    for locus in ['BRCA1','BRCA2']:
        fs=by_locus[locus];seen=set();print('LOADING:',locus,flush=True)
        with (prep/f'{locus}_preMAF_ALT.raw').open() as f:
            require(next(f).split()[6:]==[r['variant_ID']+'_'+r['ALT'] for r in fs],'ALT header')
            for line in f:
                v=line.split();fid,iid=v[:2]
                require(iid in lookup and iid not in seen and fid==lookup[iid]['FID'] and len(v)==len(fs)+6,'Genotype identity/length')
                seen.add(iid)
                x=np.asarray([s if s!='NA' else 'nan' for s in v[6:]],dtype=np.float32)
                require((np.isnan(x)|np.isin(x,[0,1,2])).all(),'Genotype values')
                X[sample_index[iid],offset:offset+len(fs)]=np.nan_to_num(x,nan=255).astype(np.uint8)
        require(seen==set(sample_index),'Genotype sample coverage');offset+=len(fs)
    return features,X


def plink_job(name,command,directory,policy_hash,outputs):
    marker=directory/(name+'.job.json')
    if marker.exists():
        saved=json.loads(marker.read_text());require(saved['policy_sha256']==policy_hash,'LD checkpoint policy')
        for filename,digest in saved['files'].items():require(sha(directory/filename)==digest,'LD checkpoint changed')
        print('RESUME:',name,flush=True);return
    print('RUNNING:',name,flush=True)
    result=subprocess.run(command,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    (directory/(name+'.console.txt')).write_text(result.stdout)
    if result.returncode:
        print(result.stdout,flush=True);raise RuntimeError('PLINK failed: '+name)
    require(all(f.exists() for f in outputs),'Expected PLINK output absent')
    put_json(marker,dict(policy_sha256=policy_hash,files={f.name:sha(f) for f in outputs}))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--project',required=True,type=Path)
    ap.add_argument('--analysis',required=True,type=Path)
    ap.add_argument('--execute',action='store_true')
    args=ap.parse_args();project,base=args.project.resolve(),args.analysis.resolve()
    require(project!=base and project not in base.parents,'Separate output directory required')
    out=base/'repeated_controlled';out.mkdir(exist_ok=True)
    prep=base/'training_ascertainment';prior=base/'ranking_controls'
    original_policy=json.loads((base/'protocol.json').read_text())
    splitpath=project/'metadata/ML/splits/sample_split_assignments.tsv'
    require(sha(splitpath)==original_policy['sources']['metadata/ML/splits/sample_split_assignments.tsv'],'Original split changed')
    cohort=rows(splitpath);lookup={r['IID']:r for r in cohort}
    require(len(cohort)==len(lookup)==2503,'Cohort identities')
    previous=json.loads((prior/'policy.json').read_text())
    require(sha(prior/'explanation_panel.tsv')==previous['explanation_panel_sha256'],'Explanation panel changed')
    explain=rows(prior/'explanation_panel.tsv')
    require(len(explain)==len({r['IID'] for r in explain})==100,'Explanation count')
    reserve_groups={r['FAMILY_GROUP'] for r in explain}
    require(len(reserve_groups)==100,'Explanation families')
    require(all(sum(r['SUPERPOP']==pop for r in explain)==20 for pop in CLASSES),'Explanation balance')
    reserved=[r for r in cohort if r['FAMILY_GROUP'] in reserve_groups]
    active=[r for r in cohort if r['FAMILY_GROUP'] not in reserve_groups]
    require(len(reserved)==137 and len(active)==2366,'Reserved/active counts')
    for r in explain:
        require(r['IID'] in lookup and lookup[r['IID']]['FAMILY_GROUP']==r['FAMILY_GROUP'],'Explanation identity')
    families=defaultdict(list)
    for r in active:families[r['FAMILY_GROUP']].append(r)
    require(len(families)==1722,'Active family count')
    require(all(len({r['SUPERPOP'] for r in rs})==1 for rs in families.values()),'Family crosses population')
    write_tsv(out/'fixed_explanation_panel.tsv',explain)
    write_tsv(out/'excluded_family_members.tsv',reserved)
    assignments=[];split_counts=[];repeat_rows={};seen_tests=[]
    for repeat,seed in enumerate(OUTER_SEEDS,1):
        outer=allocate(families,seed)
        test_groups={g for g,b in outer.items() if b==0}
        training_groups={g:rs for g,rs in families.items() if g not in test_groups}
        inner=allocate(training_groups,20261230+repeat)
        require(test_groups not in seen_tests,'Duplicate outer allocation');seen_tests.append(test_groups)
        record=[]
        for r in cohort:
            group=r['FAMILY_GROUP']
            role='reserve' if group in reserve_groups else ('test' if group in test_groups else 'train')
            fold=inner[group]+1 if role=='train' else ''
            record.append(dict(repeat=repeat,seed=seed,FID=r['FID'],IID=r['IID'],POP=r['POP'],SUPERPOP=r['SUPERPOP'],
                FAMILY_GROUP=group,PARTITION=role,VALIDATION_FOLD=fold))
        training=[r for r in record if r['PARTITION']=='train'];testing=[r for r in record if r['PARTITION']=='test']
        require(.18<=len(testing)/2366<=.22,'Outer test fraction')
        require({r['FAMILY_GROUP'] for r in training}.isdisjoint(test_groups|reserve_groups),'Outer family leakage')
        require(test_groups.isdisjoint(reserve_groups),'Explanation/test family leakage')
        for f in range(1,6):
            fitting=[r for r in training if r['VALIDATION_FOLD']!=f]
            validation=[r for r in training if r['VALIDATION_FOLD']==f]
            require({r['FAMILY_GROUP'] for r in fitting}.isdisjoint(r['FAMILY_GROUP'] for r in validation),'Inner family leakage')
            require({r['SUPERPOP'] for r in fitting}=={r['SUPERPOP'] for r in validation}==set(CLASSES),'Inner class coverage')
        directory=out/f'repeat{repeat:02d}';directory.mkdir(exist_ok=True)
        write_tsv(directory/'assignments.tsv',record)
        write_tsv(directory/'outer_training_keep.tsv',[{'#FID':r['FID'],'IID':r['IID']} for r in training])
        for f in range(1,6):
            write_tsv(directory/f'fold{f}_keep.tsv',[{'#FID':r['FID'],'IID':r['IID']} for r in training if r['VALIDATION_FOLD']!=f])
        for pop in ['ALL']+CLASSES:
            for role in ['train','test','reserve']:
                rs=[r for r in record if r['PARTITION']==role and (pop=='ALL' or r['SUPERPOP']==pop)]
                split_counts.append(dict(repeat=repeat,population=pop,partition=role,participants=len(rs),family_groups=len({r['FAMILY_GROUP'] for r in rs})))
        repeat_rows[repeat]=record;assignments.extend(record)
    write_tsv(out/'all_assignments.tsv',assignments);write_tsv(out/'split_counts.tsv',split_counts)
    policy=dict(script_sha256=sha(Path(__file__)),helpers={name:sha(Path(__file__).with_name(name)) for name in
        ['brca_matched_markers.py','run_training_ascertainment.py','run_repeated_splits.py']},
        original_split_sha256=sha(splitpath),export_manifests={l:sha(prep/f'{l}_export_complete.json') for l in ['BRCA1','BRCA2']},
        fixed_explanation_sha256=sha(out/'fixed_explanation_panel.tsv'),excluded_families_sha256=sha(out/'excluded_family_members.tsv'),
        assignments_sha256=sha(out/'all_assignments.tsv'),outer_seeds=OUTER_SEEDS,inner_seed_rule='20261230+repeat',
        population='2366 participants in1722 documented families after globally excluding137 members of100 explanation families; fixed explanation100 balanced across super-populations.',
        allocation='Ten new population-stratified whole-family outer80/20 splits; inner5bins in each outer training set. They differ from completed full-cohort repeated splits and are not directly paired with them.',
        filtering='Pre-MAF candidates: each outer training and each of its five inner fitting partitions use called-genotype MAF>=.01 and variant missingness<=.05. Common eligibility is intersection of all six masks. Outer test/explanation genotypes never select eligibility.',
        LD='Prune each inventory separately in each inner fitting partition at500kb/step1/r2=.2/order2. Common LD pool is intersection of five prune.in sets.',
        quotas='For each branch, choose largest common fraction of original579:298 locus quotas feasible across all10 repeats and3inventories. Large unpruned branch capped at877. LD-derived small quota also used for an unpruned-small control. Match counts across all repetitions; quota depends only on training-derived eligibility/LD.',
        planned_fitting='5 random panels per inventory per regime per allocation; three regimes(unpruned-large,unpruned-small,LD-small); frozen XGBoost settings. Five inner refits for ranking plus one outer-training fit for paired test classification:2700 fit references before duplicate reuse.',
        reference_groups='Per-allocation pooled LD reference from outer training only: unphased r2>=.8 within1Mb among common eligible variants. Interpretation by connected component; reference may use inner validation genotypes, but never outer test or explanation. No cross-allocation component-identity overlap claim.',
        scope='Conditional within-cohort repeated sensitivity, not external validation or nested retuning. Common universes chosen using multiple inner partitions are for descriptive fixed-panel stability; do not present inner performance as unbiased model-selection evaluation.',
        assumptions='Frozen original XGBoost depth3/250trees/lr.05/seed20261009. Preprocessing fitting-only. Same fixed explanation participants for all inner refits; training-cover SHAP references vary. Pooled LD does not ensure ancestry-specific independence or remove longer-range LD.',
        chance_and_lists='Variant/group Jaccard and Nogueira correction within each fixed panel; top5/10/20/50 where feasible; no padding zero-importance features; actual selection sizes recorded; no independent-fold tests.')
    policy_path=out/'preparation_policy.json'
    if policy_path.exists():require(json.loads(policy_path.read_text())==policy,'Controlled preparation policy differs')
    else:put_json(policy_path,policy)
    print('PASS: fixed100 explanation participants and all137 family members excluded from every fit and outer test.',flush=True)
    print('PASS: ten new controlled allocations on2366 participants; no family crosses any outer or inner boundary.',flush=True)
    for r in split_counts:
        if r['population']=='ALL' and r['partition']=='test':print('repeat',r['repeat'],'test participants',r['participants'],flush=True)
    if not args.execute:
        print('CONTROLLED SPLIT PLAN COMPLETE. No genotype values read, LD computed or models fitted.',flush=True);return
    version=subprocess.check_output(['plink2','--version'],text=True).strip()
    require('v2.0.0-a.6.9' in version,'Unexpected PLINK version')
    features,X=load_exports(prep,cohort)
    # Match the original project's cross-chromosome merge flags. Distinct
    # allele-defined records must survive; audit every resulting ID/REF/ALT.
    merge=out/'combined_preMAF'
    command=['plink2','--pfile',str(prep/'BRCA2_preMAF'),'--pmerge',str(prep/'BRCA1_preMAF'),
        '--multiallelics-already-joined','--make-pgen','--threads','4','--memory','8000','--out',str(merge)]
    plink_job('combined_preMAF_merge',command,out,sha(policy_path),[merge.with_suffix(s) for s in ['.pgen','.pvar','.psam','.log']])
    expected={r['variant_ID']:(r['REF'],r['ALT']) for r in features};observed={}
    with merge.with_suffix('.pvar').open() as f:
        header=None
        for line in f:
            if line.startswith('##'):continue
            if line.startswith('#'):header=line.strip().lstrip('#').split();continue
            r=dict(zip(header,line.split()));require(r['ID'] not in observed,'Duplicate merged variant')
            observed[r['ID']]=(r['REF'],r['ALT'])
    require(observed==expected,'Merged variants/alleles changed')
    psam=rows(merge.with_suffix('.psam'))
    require({r['IID'] for r in psam}==set(lookup),'Merged participant set')
    require(all(r.get(c,'0') in ['0','','NA','-9'] for r in psam for c in ['PAT','MAT']),'Explicit founder handling required')
    all_counts=[];eligibility_counts=[]
    for repeat,record in repeat_rows.items():
        directory=out/f'repeat{repeat:02d}'
        finished=directory/'INPUTS_COMPLETE.json'
        if finished.exists():
            saved=json.loads(finished.read_text());require(saved['policy_sha256']==sha(policy_path),'Repeat input policy changed')
            for name,digest in saved['files'].items():require(sha(directory/name)==digest,'Repeat input changed')
            all_counts.extend(saved['counts']);eligibility_counts.extend(saved['eligibility_counts'])
            print('RESUME INPUTS: repeat',repeat,flush=True);continue
        common=np.ones(len(features),dtype=bool);statistics=[];partition_counts=[]
        for partition in ['outer']+[f'fold{f}' for f in range(1,6)]:
            fit=np.array([i for i,r in enumerate(record) if r['PARTITION']=='train' and
                (partition=='outer' or r['VALIDATION_FOLD']!=int(partition[-1]))])
            keep,maf,missing=eligibility(X,fit);common &= keep
            statistics.append((partition,keep,maf,missing))
            partition_counts.append(dict(repeat=repeat,partition=partition,fitting_samples=len(fit),eligible_variants=int(keep.sum())))
        np.savez_compressed(directory/'fitting_eligibility.npz',variant_ID=np.array([r['variant_ID'] for r in features]),
            common_eligible=common,**{name+'__'+label:value for name,keep,maf,missing in statistics
                for label,value in [('keep',keep),('MAF',maf),('missing',missing)]})
        common_features=[r for r,k in zip(features,common) if k]
        write_tsv(directory/'common_eligible_variants.tsv',common_features)
        pools={kind:[r for r in common_features if kind=='extended' or
            (int(r['within_gene_boundaries'])==1)==(kind=='gene')] for kind in ['gene','extended','flank_only']}
        counts=[];retained=[]
        for kind,fs in pools.items():
            extract=directory/(kind+'_eligible.txt');extract.write_text(''.join(r['variant_ID']+'\n' for r in fs))
            eligible={r['variant_ID'] for r in fs};intersection=set(eligible)
            for fold in range(1,6):
                name=kind+f'_fold{fold}';prefix=directory/name
                command=['plink2','--pfile',str(merge),'--keep',str(directory/f'fold{fold}_keep.tsv'),
                    '--extract',str(extract),'--indep-pairwise','500kb','1','.2','--indep-order','2',
                    '--threads','4','--memory','8000','--out',str(prefix)]
                plink_job(name,command,directory,sha(policy_path),[Path(str(prefix)+s) for s in ['.prune.in','.prune.out','.log']])
                kept=(directory/(name+'.prune.in')).read_text().split();removed=(directory/(name+'.prune.out')).read_text().split()
                require(len(kept)==len(set(kept)) and len(removed)==len(set(removed)),'Duplicate pruning IDs')
                require(set(kept).isdisjoint(removed) and set(kept)|set(removed)==eligible,'LD pool partition')
                intersection &= set(kept)
            for locus in QUOTAS:
                counts.append(dict(repeat=repeat,inventory=kind,locus=locus,
                    common_unpruned=sum(r['gene_region']==locus for r in fs),
                    common_LD=sum(r['gene_region']==locus and r['variant_ID'] in intersection for r in fs)))
            retained.extend(dict(inventory=kind,variant_ID=r['variant_ID'],locus=r['gene_region']) for r in fs if r['variant_ID'] in intersection)
        write_tsv(directory/'common_LD_variants.tsv',retained)
        name='reference_LD';prefix=directory/name
        command=['plink2','--pfile',str(merge),'--keep',str(directory/'outer_training_keep.tsv'),
            '--extract',str(directory/'extended_eligible.txt'),'--r2-unphased','--ld-window','999999',
            '--ld-window-kb','1000','--ld-window-r2','.8','--threads','4','--memory','8000','--out',str(prefix)]
        plink_job(name,command,directory,sha(policy_path),[directory/'reference_LD.vcor',directory/'reference_LD.log'])
        tracked=['common_eligible_variants.tsv','common_LD_variants.tsv','reference_LD.vcor','fitting_eligibility.npz']
        put_json(finished,dict(policy_sha256=sha(policy_path),counts=counts,eligibility_counts=partition_counts,
            files={n:sha(directory/n) for n in tracked}))
        all_counts.extend(counts);eligibility_counts.extend(partition_counts)
        print('REPEAT INPUTS COMPLETE:',repeat,flush=True)
    quotas={}
    for branch,column in [('unpruned_large','common_unpruned'),('small','common_LD')]:
        scale=min([1.]+[r[column]/QUOTAS[r['locus']] for r in all_counts])
        quotas[branch]={l:math.floor(n*scale+1e-9) for l,n in QUOTAS.items()}
        require(min(quotas[branch].values())>0,'Insufficient common representatives; protocol review needed')
        require(all(quotas[branch][r['locus']]<=r[column] for r in all_counts),'Quota exceeds availability')
    write_tsv(out/'common_inventory_counts.tsv',all_counts)
    write_tsv(out/'fitting_eligibility_counts.tsv',eligibility_counts)
    report=dict(status='Repeated controlled inputs ready; no classifiers or SHAP fitted',policy_sha256=sha(policy_path),
        repeats=10,active_participants=2366,fixed_explanation=100,globally_excluded_family_members=137,
        quotas=quotas,total_features={branch:sum(q.values()) for branch,q in quotas.items()},
        feasible_small_top_k=[k for k in [5,10,20,50] if k<sum(quotas['small'].values())],
        plink_version=version,counts_sha256=sha(out/'common_inventory_counts.tsv'))
    put_json(out/'PREPARATION_COMPLETE.json',report)
    print(json.dumps(report,indent=2),flush=True)
    print('REPEATED CONTROLLED INPUTS READY. No models fitted.',flush=True)


if __name__=='__main__':main()
