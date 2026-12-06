"""A1 reporting: training MAF and pairwise-complete genotype-r2 distributions.

Uses frozen450 controlled panels/10allocations; no models or panels changed.
plan audits metadata only; run computes summaries, histograms, ECDFs, pruning
diagnostics and a direct comparison with existing PLINK high-LD records.
"""
import os
for name in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[name]='4'
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
import numpy as np
from brca_matched_markers import rows,sha,require,write_tsv,put_json
from prepare_repeated_controls import load_exports

MAF_EDGES=np.array([0,.01,.05,.10,.20,.30,.50])
LD_EDGES=np.array([0,.01,.05,.10,.20,.50,.80,1.0])
DISTANCE_BANDS=[('0_to_10kb',0,10000),('10_to_50kb',10000,50000),
    ('50_to_100kb',50000,100000),('100_to_200kb',100000,200000),
    ('200_to_500kb',200000,500000),('500_to_1000kb',500000,1000000),
    ('1000_to_2500kb',1000000,2500000)]


def stats(values):
    values=np.asarray(values,dtype=float)
    values=values[np.isfinite(values)]
    d=dict(n_valid=len(values),mean=None,SD=None,minimum=None,q05=None,q25=None,median=None,q75=None,q95=None,maximum=None)
    if len(values):
        q=np.quantile(values,[0,.05,.25,.5,.75,.95,1],method='linear')
        d.update(mean=float(values.mean()),SD=float(values.std(ddof=1)) if len(values)>1 else None,
            **dict(zip(['minimum','q05','q25','median','q75','q95','maximum'],map(float,q))))
    return d


def r_squared(raw):
    """Within-column hardcall Pearson r2, pairwise complete when calls missing.

Constant or insufficiently observed pairs are NaN, never recoded as zero LD.
"""
    if len(raw)<3:return np.full((raw.shape[1],raw.shape[1]),np.nan)
    valid=raw!=255;G=np.where(valid,raw,0).astype(np.float64)
    if valid.all():
        G-=G.mean(axis=0);cross=G.T@G;v=np.diag(cross)
        denom=v[:,None]*v[None,:]
        result=np.divide(cross*cross,denom,out=np.full_like(cross,np.nan),where=denom>0)
    else:
        V=valid.astype(np.float64);N=V.T@V
        sums=G.T@V;sum2=(G*G).T@V;cross=G.T@G
        safe=np.where(N>0,N,1)
        cov=cross-sums*sums.T/safe
        variance=sum2-sums*sums/safe;denom=variance*variance.T
        result=np.divide(cov*cov,denom,out=np.full_like(cross,np.nan),where=(denom>1e-12)&(N>=3))
    finite=result[np.isfinite(result)]
    require(not len(finite) or (finite.min()>=-1e-10 and finite.max()<=1+1e-8),'r2 out of bounds')
    return np.clip(result,0,1)


def variant_maf(raw):
    valid=raw!=255;called=valid.sum(axis=0)
    alt=np.where(valid,raw,0).sum(axis=0,dtype=np.int64)
    minor=np.minimum(alt,2*called-alt)
    maf=np.divide(minor,2*called,out=np.full(len(called),np.nan),where=called>0)
    return maf,1-called/len(raw)


def hist_records(prefix,values,edges):
    valid=np.asarray(values)[np.isfinite(values)]
    counts,_=np.histogram(valid,bins=edges)
    require(counts.sum()==len(valid),'Histogram coverage')
    return [dict(**prefix,lower=float(edges[i]),upper=float(edges[i+1]),
        upper_inclusive=int(i==len(counts)-1),count=int(n),proportion=float(n/len(valid)) if len(valid) else None)
        for i,n in enumerate(counts)]


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--project',required=True,type=Path)
    ap.add_argument('--analysis',required=True,type=Path)
    ap.add_argument('--stage',choices=['plan','run'],default='plan')
    args=ap.parse_args();project,base=args.project.resolve(),args.analysis.resolve()
    prep=base/'repeated_controlled';model=prep/'models_and_rankings';out=model/'maf_ld_distributions';out.mkdir(exist_ok=True)
    complete=json.loads((model/'REPEATED_CONTROLS_COMPLETE.json').read_text())
    require(complete['panels']==450 and complete['policy_sha256']==sha(model/'policy.json'),'Model policy changed')
    model_policy=json.loads((model/'policy.json').read_text())
    require(model_policy['panel_plan_sha256']==sha(model/'panel_variants.tsv'),'Panel plan changed')
    prep_policy=json.loads((prep/'preparation_policy.json').read_text())
    require(prep_policy['assignments_sha256']==sha(prep/'all_assignments.tsv'),'Assignments changed')
    splitpath=project/'metadata/ML/splits/sample_split_assignments.tsv'
    require(sha(splitpath)==prep_policy['original_split_sha256'],'Cohort changed')
    cohort=rows(splitpath);lookup={r['IID']:r for r in cohort}
    require(len(cohort)==len(lookup)==2503,'Cohort size')
    features=[];feature_prep=base/'training_ascertainment'
    for locus in ['BRCA1','BRCA2']:
        require(sha(feature_prep/f'{locus}_export_complete.json')==prep_policy['export_manifests'][locus],'Export manifest changed')
        features.extend(rows(feature_prep/f'{locus}_features.tsv'))
    index={r['variant_ID']:i for i,r in enumerate(features)}
    plans=defaultdict(list)
    for r in rows(model/'panel_variants.tsv'):
        require(features[int(r['column'])]['variant_ID']==r['variant_ID'],'Panel column identity')
        plans[r['panel_id']].append(r)
    require(len(plans)==450,'Panel count')
    assignments=defaultdict(list)
    for r in rows(prep/'all_assignments.tsv'):assignments[int(r['repeat'])].append(r)
    input_hashes={}
    for repeat in range(1,11):
        directory=prep/f'repeat{repeat:02d}';record=json.loads((directory/'INPUTS_COMPLETE.json').read_text())
        for filename in ['fitting_eligibility.npz','reference_LD.vcor']:
            require(sha(directory/filename)==record['files'][filename],'Repeat LD/MAF input changed')
        input_hashes[f'repeat{repeat:02d}/INPUTS_COMPLETE.json']=sha(directory/'INPUTS_COMPLETE.json')
    policy=dict(script_sha256=sha(Path(__file__)),helpers={name:sha(Path(__file__).with_name(name)) for name in
        ['brca_matched_markers.py','prepare_repeated_controls.py']},panel_plan_sha256=sha(model/'panel_variants.tsv'),
        assignments_sha256=sha(prep/'all_assignments.tsv'),inputs=input_hashes,
        participants='Each allocation outer-training participants only; fixed explanation families and test participants excluded.',
        MAF='Called diploid minor allele frequency per variant, unweighted by SHAP. Verify against saved outer-training eligibility statistics.',
        LD='Squared Pearson correlation of ALT hardcall dosages; pairwise complete when missing; exclude undefined constant/insufficient pairs and report their count. No genotype imputation for LD.',
        windows='Same-locus unique variant pairs only; no cross-chromosome pairs. Primary distances0-500kb inclusive, plus all same-locus pairs and prespecified distance bands. Zero-distance allele-defined records retained and counted.',
        distance_bands=[list(band) for band in DISTANCE_BANDS],maf_histogram_edges=MAF_EDGES.tolist(),r2_histogram_edges=LD_EDGES.tolist(),
        histogram_convention='Bins left-inclusive/right-exclusive, except final right-inclusive. ECDFs include values <= grid point.',
        aggregation='First average five panel distribution summaries/proportions within each allocation/condition/scope; then summarise ten allocation means. No pooling of repeated markers or pairs as independent observations.',
        diagnostics='For LD-small panels also calculate500kb r2 in each original inner fitting partition. Report counts above .2+2e-5 separately from outer-training LD, which can differ.',
        validation='Compare a deterministic sample of saved PLINK r2>=.8 pairs with direct pairwise-complete correlation; numerical agreement within1e-5. Test r2 implementation with missingness/constant toy examples.',
        limitations='Overlapping panels, family-related participants and repeated allocations; descriptive distributions, no independent-pair inference. Physical-distance opportunities and genomic coverage differ even at matched feature counts. Pooled training LD, not ancestry-specific LD.')
    policy_path=out/'policy.json'
    if policy_path.exists():require(json.loads(policy_path.read_text())==policy,'Distribution policy changed')
    else:put_json(policy_path,policy)
    print('PASS:450 frozen panels across10 allocations linked to saved training-only MAF and LD inputs.',flush=True)
    if args.stage=='plan':
        print('DISTRIBUTION PLAN READY. No LD distributions computed yet.',flush=True);return
    loaded_features,X=load_exports(feature_prep,cohort)
    require(loaded_features==features,'Loaded metadata order changed')
    maf_rows=[];maf_hist=[];ld_rows=[];ld_hist=[];curves=[];diagnostics=[];plink_checks=[]
    for repeat in range(1,11):
        record=assignments[repeat]
        require([r['IID'] for r in record]==[r['IID'] for r in cohort],'Allocation row order')
        outer=np.array([i for i,r in enumerate(record) if r['PARTITION']=='train'])
        folds={f:np.array([i for i,r in enumerate(record) if r['PARTITION']=='train' and int(r['VALIDATION_FOLD'])!=f]) for f in range(1,6)}
        directory=prep/f'repeat{repeat:02d}'
        with np.load(directory/'fitting_eligibility.npz',allow_pickle=False) as a:
            require(a['variant_ID'].tolist()==[r['variant_ID'] for r in features],'MAF reference order')
            stored_maf=a['outer__MAF'].copy();stored_missing=a['outer__missing'].copy()
        # Deterministically validate up to100 high-LD records per allocation.
        check_pairs=[]
        with (directory/'reference_LD.vcor').open(newline='') as f:
            for r in csv.DictReader(f,delimiter='\t'):
                check_pairs.append(r)
                if len(check_pairs)==100:break
        for r in check_pairs:
            ia,ib=index[r['ID_A']],index[r['ID_B']];raw=X[np.ix_(outer,[ia,ib])]
            computed=float(r_squared(raw)[0,1]);expected=float(r['UNPHASED_R2'])
            require(np.isfinite(computed) and abs(computed-expected)<=1e-5,'PLINK LD comparison failed')
            plink_checks.append(dict(repeat=repeat,variant_A=r['ID_A'],variant_B=r['ID_B'],PLINK_r2=expected,
                calculated_r2=computed,absolute_difference=abs(computed-expected)))
        for pid,panel in plans.items():
            if int(panel[0]['repeat'])!=repeat:continue
            prefix=dict(panel_id=pid,repeat=repeat,regime=panel[0]['regime'],inventory=panel[0]['inventory'],draw=int(panel[0]['draw']))
            columns=np.array([int(r['column']) for r in panel]);raw=X[np.ix_(outer,columns)]
            maf,missing=variant_maf(raw)
            require(np.allclose(maf,stored_maf[columns],rtol=0,atol=1e-12,equal_nan=True)
                and np.allclose(missing,stored_missing[columns],rtol=0,atol=1e-12),'Outer MAF/missingness reference mismatch')
            require((maf>=.01-1e-12).all() and (missing<=.05+1e-12).all(),'Candidate eligibility threshold')
            scope_indices={'combined':np.arange(len(panel))}
            scope_indices.update({l:np.array([j for j,r in enumerate(panel) if r['locus']==l]) for l in ['BRCA1','BRCA2']})
            for scope,positions in scope_indices.items():
                info=dict(**prefix,scope=scope)
                values=maf[positions]
                maf_rows.append(dict(**info,variants=len(values),mean_missing_fraction=float(missing[positions].mean()),**stats(values)))
                maf_hist.extend(hist_records(info,values,MAF_EDGES))
                grid=np.linspace(0,.5,101);sorted_values=np.sort(values)
                curves.extend(dict(**info,measure='MAF',grid=float(v),proportion=float(np.searchsorted(sorted_values,v,side='right')/len(values))) for v in grid)
            all_values=[];all_distances=[];locus_values={};locus_distances={}
            for locus in ['BRCA1','BRCA2']:
                positions=scope_indices[locus];R=r_squared(raw[:,positions]);i,j=np.triu_indices(len(positions),1)
                values=R[i,j]
                genomic=np.array([int(features[columns[p]]['position']) for p in positions])
                distances=np.abs(genomic[i]-genomic[j])
                locus_values[locus]=values;locus_distances[locus]=distances
                all_values.append(values);all_distances.append(distances)
                if prefix['regime']=='LD_small':
                    for f,fitting in folds.items():
                        fold_R=r_squared(X[np.ix_(fitting,columns[positions])]);v=fold_R[i,j]
                        v=v[(distances<=500000)&np.isfinite(v)]
                        diagnostics.append(dict(**prefix,locus=locus,fold=f,fitting_samples=len(fitting),
                            pairs=len(v),maximum_r2=float(v.max()) if len(v) else None,
                            pairs_above_0_2_tolerance=int((v>.2+2e-5).sum())))
            locus_values['combined']=np.concatenate(all_values);locus_distances['combined']=np.concatenate(all_distances)
            for scope,values in locus_values.items():
                distances=locus_distances[scope];info=dict(**prefix,scope=scope)
                masks=[('within_500kb',distances<=500000),('all_same_locus',np.ones(len(values),dtype=bool))]
                masks += [(label,(distances>=lo if lo==0 else distances>lo)&(distances<=hi)) for label,lo,hi in DISTANCE_BANDS]
                for window,mask in masks:
                    observed=values[mask];valid=observed[np.isfinite(observed)]
                    details=stats(observed)
                    ld_rows.append(dict(**info,window=window,pairs_considered=len(observed),undefined_pairs=int((~np.isfinite(observed)).sum()),
                        zero_distance_pairs=int((distances[mask]==0).sum()),
                        fraction_r2_ge_0_2=float((valid>=.2).mean()) if len(valid) else None,
                        fraction_r2_ge_0_8=float((valid>=.8).mean()) if len(valid) else None,**details))
                    ld_hist.extend(hist_records(dict(**info,window=window),valid,LD_EDGES))
                    if window=='within_500kb':
                        grid=np.linspace(0,1,101);sv=np.sort(valid)
                        curves.extend(dict(**info,measure='LD_r2',grid=float(v),proportion=float(np.searchsorted(sv,v,side='right')/len(sv)) if len(sv) else None) for v in grid)
            print('DISTRIBUTIONS COMPLETE:',pid,flush=True)
    write_tsv(out/'panel_MAF_summary.tsv',maf_rows);write_tsv(out/'panel_MAF_histograms.tsv',maf_hist)
    write_tsv(out/'panel_LD_summary.tsv',ld_rows);write_tsv(out/'panel_LD_histograms.tsv',ld_hist)
    write_tsv(out/'panel_ECDFs.tsv',curves);write_tsv(out/'inner_fitting_LD_diagnostics.tsv',diagnostics)
    write_tsv(out/'PLINK_LD_crosscheck.tsv',plink_checks)
    # Average panel summaries within repeat first. Undefined estimates remain
    # missing; record number of defined panels rather than assigning zero.
    def aggregate(data,keys,fields,filename):
        cells=defaultdict(list)
        for r in data:cells[(r['repeat'],)+tuple(r[k] for k in keys)].append(r)
        repeat_rows=[]
        for key,rs in cells.items():
            result=dict(repeat=key[0],**dict(zip(keys,key[1:])),panels=len(rs))
            for field in fields:
                v=[r[field] for r in rs if r[field] is not None]
                result[field]=float(np.mean(v)) if v else None
                result[field+'_defined_panels']=len(v)
            repeat_rows.append(result)
        across=defaultdict(list)
        for r in repeat_rows:across[tuple(r[k] for k in keys)].append(r)
        final=[]
        for key,rs in across.items():
            result=dict(zip(keys,key));result['allocations']=len(rs)
            for field in fields:
                v=[r[field] for r in rs if r[field] is not None]
                result[field+'_mean']=float(np.mean(v)) if v else None
                result[field+'_allocation_SD']=float(np.std(v,ddof=1)) if len(v)>1 else None
                result[field+'_defined_allocations']=len(v)
            final.append(result)
        write_tsv(out/('per_allocation_'+filename),repeat_rows);write_tsv(out/filename,final)
        return final
    aggregate(maf_rows,['regime','inventory','scope'],['mean','q05','q25','median','q75','q95','mean_missing_fraction'],'MAF_distribution_summary.tsv')
    aggregate(ld_rows,['regime','inventory','scope','window'],['mean','q05','q25','median','q75','q95','pairs_considered','n_valid',
        'undefined_pairs','fraction_r2_ge_0_2','fraction_r2_ge_0_8'],'LD_distribution_summary.tsv')
    aggregate(maf_hist,['regime','inventory','scope','lower','upper'],['proportion'],'MAF_histogram_summary.tsv')
    aggregate(ld_hist,['regime','inventory','scope','window','lower','upper'],['proportion'],'LD_histogram_summary.tsv')
    aggregate(curves,['regime','inventory','scope','measure','grid'],['proportion'],'ECDF_summary.tsv')
    complete=dict(status='MAF and LD distributions complete',panels=450,allocations=10,
        policy_sha256=sha(policy_path),numpy_version=np.__version__,
        MAF_reference_checks=450,PLINK_pairs_checked=len(plink_checks),
        maximum_PLINK_absolute_difference=max(r['absolute_difference'] for r in plink_checks),
        inner_pruning_diagnostic_rows=len(diagnostics),inner_pairs_above_threshold=sum(r['pairs_above_0_2_tolerance'] for r in diagnostics),
        no_models_refitted=True,outputs_sha256={p.name:sha(p) for p in out.iterdir() if p.is_file() and p.suffix=='.tsv'})
    put_json(out/'COMPLETE.json',complete)
    print(json.dumps({k:v for k,v in complete.items() if k!='outputs_sha256'},indent=2),flush=True)
    print('A1 MAF/LD DISTRIBUTIONS COMPLETE. No models or frozen panels changed.',flush=True)


if __name__=='__main__':main()
