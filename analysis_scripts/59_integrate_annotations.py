from pathlib import Path
from collections import defaultdict
import argparse,csv,json,hashlib
ap=argparse.ArgumentParser();ap.add_argument('--project',default='/mnt/c/BRCA_October26');ap.add_argument('--output');a=ap.parse_args()
p=Path(a.project);out=Path(a.output) if a.output else p/'analysis/annotation/integrated';out.mkdir(parents=True,exist_ok=True)
sources=[]
def read(relative):
    path=p/relative;sources.append(path)
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))
inventory=read('analysis/annotation/input/BRCA_annotation_variant_inventory.tsv');ids={r['variant_ID'] for r in inventory};assert len(ids)==len(inventory)==20943
identity={r['variant_ID']:r for r in inventory}
def index(rows,complete=True):
    result={r['variant_ID']:r for r in rows};assert len(result)==len(rows),'Duplicate variant status rows'
    assert set(result)==ids if complete else set(result)<=ids
    for vid,r in result.items():
        for k in ['gene_region','chromosome','position','REF','ALT','within_gene_boundaries']:
            if k in r:assert r[k]==identity[vid][k],f'Identity mismatch: {vid}, {k}'
    return result
vep=index(read('analysis/annotation/VEP_summary/Variant_inventory.tsv'))
clinstatus=index(read('analysis/annotation/ClinVar/ClinVar_match_status_all_variants.tsv'))
enc=index(read('analysis/annotation/ENCODE/ENCODE_variant_status.tsv'))
gtstatus=index(read('analysis/annotation/GTEx/GTEx_variant_status.tsv'))
gnstatus=index(read('analysis/annotation/gnomAD/gnomAD_variant_status.tsv'))
clin=defaultdict(list);gt=defaultdict(list)
for r in read('analysis/annotation/ClinVar/ClinVar_exact_match_records.tsv'):
    assert r['variant_ID'] in ids
    for k in ['chromosome','position','REF','ALT']:assert r[k]==identity[r['variant_ID']][k]
    clin[r['variant_ID']].append(r)
for r in read('analysis/annotation/GTEx/GTEx_matched_records_gene_names.tsv'):
    assert r['variant_ID'] in ids
    for k in ['chromosome','position','REF','ALT']:assert r[k]==identity[r['variant_ID']][k]
    gt[r['variant_ID']].append(r)
gn=index(read('analysis/annotation/gnomAD/gnomAD_exact_match_records.tsv'),False)
def union(rows,key):return ';'.join(sorted({r[key] for r in rows if r.get(key)}))
combined=[]
for v in inventory:
    vid=v['variant_ID'];vv=vep[vid];ee=enc[vid];cr=clin.get(vid,[]);gr=gt.get(vid,[]);nr=gn.get(vid)
    assert int(clinstatus[vid]['matched_records'])==len(cr)
    assert int(clinstatus[vid]['exact_match'])==int(bool(cr))
    assert int(gtstatus[vid]['significant_eQTL_records'])==len(gr)
    assert int(gnstatus[vid]['matched_records'])==int(nr is not None)
    targets={r['BRCA_target'] for r in gr}
    r={**v,'VEP_highest_impact':vv['highest_VEP_impact_any_feature'],'VEP_consequence_terms':vv['all_consequence_terms'],'VEP_gene_symbols':vv['annotated_gene_symbols'],
       'VEP_has_canonical_transcript':int(int(vv['canonical_transcript_records'])>0),
       'ClinVar_matched_records':len(cr),'ClinVar_variation_IDs':union(cr,'ClinVar_variation_ID'),'ClinVar_germline_labels':union(cr,'CLNSIG'),
       'ClinVar_records_without_CLNSIG':sum(not r['CLNSIG'] for r in cr),
       'cCRE_primary_overlap':int(ee['primary_cCRE_overlap']),'cCRE_classes':ee['primary_cCRE_classes'],'cCRE_IDs':ee['primary_cCRE_IDs'],
       'cCRE_insertion_boundary_contacts':int(ee['insertion_boundary_contacts']),
       'GTEx_association_records':len(gr),'GTEx_eGene_names':union(gr,'GENCODE_gene_name'),'GTEx_eGene_IDs':union(gr,'GTEx_gene_ID'),'GTEx_tissues':union(gr,'tissue'),
       'GTEx_BRCA1_expression_match':int('BRCA1' in targets),'GTEx_BRCA2_expression_match':int('BRCA2' in targets),
       'gnomAD_match_status':gnstatus[vid]['match_status'],'gnomAD_FILTER':nr['gnomAD_FILTER'] if nr else '',
       'gnomAD_AF':float(nr['gnomAD_AF']) if nr and nr['gnomAD_AF']!='.' else None,
       'gnomAD_AN':int(nr['gnomAD_AN']) if nr and nr['gnomAD_AN']!='.' else None}
    for group in ['afr','amr','eas','nfe','sas']:
        value=nr.get('gnomAD_AF_'+group,'.') if nr else '.'
        r['gnomAD_AF_'+group]=float(value) if value!='.' else None
    combined.append(r)
assert len(combined)==20943 and {r['variant_ID'] for r in combined}==ids
heads=list(combined[0]);summary=[]
for gene in ['BRCA1','BRCA2']:
    for scope in ['gene_boundaries','gene_plus_1Mb_flanks']:
        rr=[r for r in combined if r['gene_region']==gene and (scope!='gene_boundaries' or r['within_gene_boundaries']=='1')]
        summary.append({'gene_region':gene,'scope':scope,'variants':len(rr),'VEP_HIGH_variants':sum(r['VEP_highest_impact']=='HIGH' for r in rr),'ClinVar_matched_variants':sum(r['ClinVar_matched_records']>0 for r in rr),'cCRE_overlap_variants':sum(r['cCRE_primary_overlap'] for r in rr),'GTEx_matched_variants':sum(r['GTEx_association_records']>0 for r in rr),'gnomAD_PASS_matched_variants':sum(r['gnomAD_FILTER']=='PASS' for r in rr)})
def save(name,rr):
    with (out/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rr[0]),delimiter='\t');w.writeheader();w.writerows(rr)
save('Integrated_variant_inventory.tsv',combined);save('Annotation_scope_summary.tsv',summary)
specs=[{'name':'Annotation summary','headers':list(summary[0]),'rows':[[r[k] for k in summary[0]] for r in summary]},
       {'name':'Integrated inventory','headers':heads,'rows':[[r[k] for k in heads] for r in combined]}]
(out/'workbook_data.json').write_text(json.dumps(specs))
with (out/'integration_source_SHA256.txt').open('w') as f:
    for path in sources:
        h=hashlib.sha256()
        with path.open('rb') as src:
            for block in iter(lambda:src.read(8*1024*1024),b''):h.update(block)
        f.write(f'{h.hexdigest()}  {path}\n')
(out/'integration_policy.txt').write_text('No score, ranking or pathogenicity inference applied. VEP HIGH is predicted impact, not clinical pathogenicity. ClinVar label unions are summaries; original classification/review/condition associations remain in source records. GTEx gene names and targets use GENCODE v26. cCRE overlap does not establish BRCA regulation. gnomAD PASS defines primary frequency context; all matched filters remain visible. Missing frequencies are blank, not zero. Gene and extended scopes overlap. Evidence columns can overlap and must not be summed to count unique variants.\n')
print((out/'Annotation_scope_summary.tsv').read_text())
print('PASS: all 20,943 variant identities preserved and source status inventories have matching ID sets.')
print('No ranking, evidence score or disease association inferred.')
print('Excel-ready inventory and compact summary saved:',out)
print('Gene-boundary counts are included in extended-region counts; evidence columns overlap.')
