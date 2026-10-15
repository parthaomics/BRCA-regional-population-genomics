from pathlib import Path
import argparse,csv,gzip,re,json
ap=argparse.ArgumentParser();ap.add_argument('--project',default='/mnt/c/BRCA_October26');ap.add_argument('--output');a=ap.parse_args()
p=Path(a.project);out=Path(a.output) if a.output else p/'analysis/annotation/GTEx_summary';out.mkdir(parents=True,exist_ok=True)
def read(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))
mapping=read(p/'analysis/annotation/GTEx/GTEx_gene_name_mapping.tsv');by={r['GTEx_gene_ID']:r for r in mapping};assert len(by)==len(mapping)==98
gtf={}
with gzip.open(p/'reference/GENCODE_v26/gencode.v26.annotation.gtf.gz','rt') as f:
    for line in f:
        if line.startswith('#'):continue
        c=line.rstrip().split('\t')
        if c[2]!='gene':continue
        attrs=dict(re.findall(r'(\w+) "([^"]*)";',c[8]));gid=attrs.get('gene_id')
        if gid not in by:continue
        assert gid not in gtf
        gtf[gid]=[attrs['gene_name'],attrs['gene_type'],c[0],c[3],c[4],c[6]]
fields=['GENCODE_gene_name','GENCODE_gene_type','GENCODE_chromosome','GENCODE_start_1based','GENCODE_end_1based','GENCODE_strand']
for gid,r in by.items():
    assert [r[k] for k in fields]==gtf[gid] and r['gene_mapping_status']=='exact_versioned_gene_ID'
original=read(p/'analysis/annotation/GTEx/GTEx_matched_records.tsv');annotated=read(p/'analysis/annotation/GTEx/GTEx_matched_records_gene_names.tsv');assert len(original)==len(annotated)==25880
for x,y in zip(original,annotated):
    assert all(y[k]==v for k,v in x.items())
    assert all(y[k]==by[x['GTEx_gene_ID']][k] for k in fields+['gene_mapping_status','BRCA_target'])
specs=json.loads((out/'workbook_data.json').read_text())
specs=[s for s in specs if s['name'] in ('GTEx summary','Tissue summary','Matched records')]
records=next(s for s in specs if s['name']=='Matched records')
gidcol=records['headers'].index('GTEx_gene_id');namefields=['GENCODE_gene_name','gene_mapping_status','BRCA_target']
if 'GENCODE_gene_name' not in records['headers']:
    records['headers']+=namefields
    for row in records['rows']:row += [by[row[gidcol]][k] for k in namefields]
target=read(p/'analysis/annotation/GTEx/GTEx_BRCA_target_summary.tsv')
for r in target:
    rr=[x for x in annotated if x['gene_region']==r['gene_region'] and x['BRCA_target']==r['eGene_target'] and (r['scope']!='gene_boundaries' or x['within_gene_boundaries']=='1')]
    assert [int(r[k]) for k in ['matched_variants','association_records','unique_eGene_IDs']]==[len({x['variant_ID'] for x in rr}),len(rr),len({x['GTEx_gene_ID'] for x in rr})]
    assert r['tissues']==';'.join(sorted({x['tissue'] for x in rr}))
specs.append({'name':'Target gene summary','headers':list(target[0]),'rows':[[int(r[k]) if k in ('matched_variants','association_records','unique_eGene_IDs') else r[k] for k in target[0]] for r in target]})
specs.append({'name':'Gene mapping','headers':list(mapping[0]),'rows':[[r[k] for k in mapping[0]] for r in mapping]})
brca=[r for r in annotated if r['BRCA_target']=='BRCA2'];assert len(brca)==10 and all(r['tissue']=='Breast_Mammary_Tissue' and r['within_gene_boundaries']=='1' for r in brca)
heads=['variant_ID','REF','ALT','GENCODE_gene_name','tissue','pval_nominal','slope','slope_se','GTEx_gene_ID']
rr=[]
for r in sorted(brca,key=lambda r:int(r['position'])):
    raw=json.loads(r['GTEx_source_record_JSON']);rr.append([float(raw[k]) if k=='slope_se' else float(r[k]) if k in ('pval_nominal','slope') else r[k] for k in heads])
specs.insert(0,{'name':'BRCA2 expression eQTLs','headers':heads,'rows':rr})
(out/'workbook_data.json').write_text(json.dumps(specs))
print('PASS: 98 gene mappings independently reconciled to GENCODE v26; all 25,880 source associations preserved.')
print('PASS: target summaries and 10 BRCA2-expression associations in breast mammary tissue verified.')
print('No matched BRCA1-expression association in these six significant-association files; this does not establish absence of regulation.')
