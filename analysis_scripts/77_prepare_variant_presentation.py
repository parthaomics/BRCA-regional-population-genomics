"""Balanced descriptive population-informative tag-variant presentation tables."""
import argparse,csv,hashlib,json,math
from pathlib import Path
from collections import defaultdict

def read(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()
def write(p,data):
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),delimiter='\t');w.writeheader();w.writerows(data)

ap=argparse.ArgumentParser();ap.add_argument('--project',default='/mnt/c/BRCA_October26');ap.add_argument('--out',default=None)
args=ap.parse_args();p=Path(args.project)
out=Path(args.out) if args.out else p/'analysis/ML/variant_presentation';out.mkdir(parents=True,exist_ok=True)
verified=p/'analysis/ML/SHAP_stability/verified'
candidate_path=verified/'annotated_training_candidates.tsv'
candidates=read(candidate_path);assert len(candidates)==529
verification=json.loads((verified/'verification_policy.json').read_text())
assert sha(p/'analysis/ML/SHAP_stability/STABILITY_COMPLETE.json')==verification['source_stability_manifest_sha256']
assert sha(p/'analysis/annotation/integrated/Integrated_variant_inventory.tsv')==verification['annotation_inventory_sha256']
annotations={r['variant_ID']:r for r in read(p/'analysis/annotation/integrated/Integrated_variant_inventory.tsv')}
stability={(r['dataset'],r['variant_ID']):r for r in read(p/'analysis/ML/SHAP_stability/variant_ranking_stability.tsv')}
for r in candidates:
    original=stability[(r['dataset'],r['variant_ID'])]
    assert int(original['folds_in_top50'])>0
    for key,value in original.items():assert r[key]==value
    for key,value in annotations[r['variant_ID']].items():assert r[key]==value
source_hashes={str(candidate_path):sha(candidate_path)}
frequency={};pops=['AFR','AMR','EAS','EUR','SAS']
for gene in ['BRCA1','BRCA2']:
    for scope in ['gene','flank1Mb']:
        file=p/f'tables/{gene}_{scope}_5superpop_frequency_comparison.tsv'
        data=read(file);index={r['ID']:r for r in data};assert len(data)==len(index)
        frequency[(gene,scope)]=index;source_hashes[str(file)]=sha(file)
        for r in data:
            assert r['ID']==f"{r['CHROM']}:{r['POS']}:{r['REF']}:{r['ALT']}"
            vals=[float(r['ALT_AF_'+pop]) for pop in pops]
            assert all(0<=v<=1 for v in vals)
            assert all(int(r['OBS_ALLELES_'+pop])>0 for pop in pops)
            assert math.isclose(max(vals)-min(vals),float(r['MAX_DIFF']),abs_tol=1e-10,rel_tol=1e-10)
definitions_path=p/'tables/haplotypes/block_definitions.tsv'
markers_path=p/'tables/haplotypes/block_marker_order.tsv'
definitions=read(definitions_path);definitions={(r['gene'],r['block_ID']):r for r in definitions}
marker_rows=read(markers_path);membership=defaultdict(set);definition_markers=defaultdict(set)
for r in marker_rows:
    assert (r['gene'],r['block_ID']) in definitions
    assert r['variant_ID']==f"{r['chromosome']}:{r['position']}:{r['REF']}:{r['ALT']}"
    membership[r['variant_ID']].add(r['block_ID']);definition_markers[(r['gene'],r['block_ID'])].add(r['variant_ID'])
for key,r in definitions.items():assert len(definition_markers[key])==int(r['markers'])
source_hashes[str(definitions_path)]=sha(definitions_path);source_hashes[str(markers_path)]=sha(markers_path)
joined=[];keys=set()
for r in candidates:
    k=(r['dataset'],r['variant_ID']);assert k not in keys;keys.add(k)
    scope=r['dataset'].rsplit('_',1)[1];f=frequency[(r['gene_region'],scope)][r['variant_ID']]
    for left,right in [('chromosome','CHROM'),('position','POS'),('REF','REF'),('ALT','ALT')]:assert r[left]==f[right]
    row=dict(r)
    for pop in pops:
        row['ALT_AF_'+pop]=float(f['ALT_AF_'+pop]);row['OBS_ALLELES_'+pop]=int(f['OBS_ALLELES_'+pop])
    row['maximum_superpopulation_AF_difference']=float(f['MAX_DIFF'])
    row['lowest_AF_groups']=f['LOWEST_AF_GROUPS'];row['highest_AF_groups']=f['HIGHEST_AF_GROUPS']
    blocks=sorted(membership.get(r['variant_ID'],set()));row['exact_phased_SNP_block_marker_IDs']=';'.join(blocks)
    row['phased_SNP_block_marker_membership']=int(bool(blocks))
    row['main_table_selected']=0
    joined.append(row)

# Select within combined-model lists only. Quotas make presentation balanced;
# they are not a statistical cutoff or a claim of clinical importance.
chosen=[]
for scope,boundary in [('gene','1'),('flank1Mb','0')]:
    for gene in ['BRCA1','BRCA2']:
        eligible=[r for r in joined if r['dataset']=='combined_'+scope and r['gene_region']==gene
                  and r['within_gene_boundaries']==boundary]
        eligible.sort(key=lambda r:(-int(r['folds_in_top50']),-float(r['mean_fold_mean_absolute_SHAP']),r['variant_ID']))
        if len(eligible)<5:raise ValueError(f'Fewer than five eligible variants: {scope} {gene}; do not silently change the rule')
        for rank,r in enumerate(eligible[:5],1):
            r['main_table_selected']=1
            r['presentation_stratum_rank']=rank
            chosen.append(r)
# Ensure identical field sets for the full supplementary evidence table.
for r in joined:r.setdefault('presentation_stratum_rank','')
assert len(chosen)==20 and len({r['variant_ID'] for r in chosen})==20
main=[]
for r in chosen:
    brca_targets=[g for g in ['BRCA1','BRCA2'] if r['GTEx_'+g+'_expression_match']=='1']
    if int(r['GTEx_association_records'])==0:gtex='No matched significant association'
    else:
        names={v for v in r['GTEx_eGene_IDs'].split(';') if v}
        gtex='; '.join(brca_targets) if brca_targets else f'Other eGenes ({len(names)})'
        if brca_targets and len(names)>len(brca_targets):gtex+=f'; other eGenes ({len(names)-len(brca_targets)})'
    clinical=r['ClinVar_germline_labels'] or ('No populated CLNSIG' if int(r['ClinVar_matched_records']) else 'No exact match')
    main.append(dict(gene=r['gene_region'],scope='Gene boundaries' if r['within_gene_boundaries']=='1' else 'Outside gene, within 1 Mb flanks',
        variant_GRCh38=f"chr{r['chromosome']}:{r['position']} {r['REF']}>{r['ALT']}",
        top50_training_folds=int(r['folds_in_top50']),mean_fold_absolute_SHAP=float(r['mean_fold_mean_absolute_SHAP']),
        maximum_AF_difference=r['maximum_superpopulation_AF_difference'],VEP_highest_impact=r['VEP_highest_impact'],
        cCRE_classes=r['cCRE_classes'] or 'No primary overlap',GTEx_target_context=gtex,ClinVar_CLNSIG=clinical))
write(out/'main_variant_presentation.tsv',main);write(out/'complete_candidate_evidence.tsv',joined)
policy={'selection':'Five variants per gene from combined gene-boundary model and five per gene outside boundaries from combined gene-plus-1-Mb model.',
    'eligibility':'Appeared in a training-fold top-50 list in at least one fold. No held-out rank or performance is used for inclusion or ordering.',
    'ordering':'Within each gene and scope: descending training-fold top-50 recurrence; descending mean fold mean absolute SHAP; ascending variant ID for exact ties.',
    'purpose':'Balanced representative presentation, not an unrestricted global top-20 ranking, significance threshold or validated biological evidence score.',
    'annotations':'Annotation evidence and pooled super-population allele-frequency differences are context, not selection weights. Unmatched clinical records are not benign.',
    'haplotypes':'Exact marker membership in existing phased SNP block definitions only; no interval-only assignment or causal/regulatory claim.',
    'FST':'Region-level pairwise FST is not assigned to individual variants; per-variant FST is not included in this table.',
    'records':len(joined),'main_rows':20,'source_sha256':source_hashes,'script_sha256':sha(Path(__file__))}
(out/'presentation_policy.json').write_text(json.dumps(policy,indent=2)+'\n')
integer={'position','within_gene_boundaries','folds_in_top50','folds_with_nonzero_SHAP','VEP_has_canonical_transcript',
 'ClinVar_matched_records','ClinVar_records_without_CLNSIG','cCRE_primary_overlap','cCRE_insertion_boundary_contacts',
 'GTEx_association_records','GTEx_BRCA1_expression_match','GTEx_BRCA2_expression_match','gnomAD_AN',
 'phased_SNP_block_marker_membership','main_table_selected','presentation_stratum_rank','top50_training_folds'}
def spec(name,data):
    headers=list(data[0]);converted=[]
    for r in data:
        row=[]
        for key in headers:
            v=r[key]
            if v=='':v=None
            elif key in integer or key.endswith('_positive_SHAP_rank') or key.startswith('OBS_ALLELES_'):v=int(v)
            elif 'SHAP' in key or key.startswith('ALT_AF_') or key.startswith('gnomAD_AF'):v=float(v)
            row.append(v)
        converted.append(row)
    return dict(name=name,headers=headers,rows=converted)
payload=[spec('Main variant table',main),spec('Candidate evidence',joined)]
(out/'workbook_data.json').write_text(json.dumps(payload,indent=2)+'\n')
print('PRESENTATION CHECKS PASSED: 20 unique main-table variants; 529 supplementary model-variant records.')
print('Exact allele-frequency and phased SNP-block marker joins checked.')
print('Selection uses training-fold recurrence and SHAP only; annotations are contextual evidence.')
print('Balanced presentation quotas are descriptive, not a clinical or statistical significance threshold.')
print(f'Output: {out}')
