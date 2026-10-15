from pathlib import Path
import argparse,csv,gzip,json,math
from collections import defaultdict
ap=argparse.ArgumentParser();ap.add_argument('--project',default='/mnt/c/BRCA_October26');ap.add_argument('--output');a=ap.parse_args()
p=Path(a.project);out=Path(a.output) if a.output else p/'analysis/annotation/GTEx_summary';out.mkdir(parents=True,exist_ok=True)
def read(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))
inv=read(p/'analysis/annotation/input/BRCA_annotation_variant_inventory.tsv');inventory={r['variant_ID']:r for r in inv};assert len(inv)==len(inventory)==20943
normal={}
with gzip.open(p/'analysis/annotation/GTEx/GTEx_chr13_chr17_normalised.vcf.gz','rt') as f:
    for line in f:
        if line.startswith('#'):continue
        c,pos,vid,ref,alt,*_=line.rstrip().split('\t');assert vid not in normal;normal[vid]=(c,int(pos),ref,alt)
rows=read(p/'analysis/annotation/GTEx/GTEx_matched_records.tsv');export={}
for r in rows:
    v=inventory[r['variant_ID']]
    assert all(r[k]==v[k] for k in v)
    assert normal[r['GTEx_variant_ID']]==(v['chromosome'],int(v['position']),v['REF'],v['ALT'])
    raw=json.loads(r['GTEx_source_record_JSON'])
    assert raw['variant_id']==r['GTEx_variant_ID'] and raw['gene_id']==r['GTEx_gene_ID']
    assert float(raw['pval_nominal'])==float(r['pval_nominal']) and float(raw['slope'])==float(r['slope'])
    key=(r['tissue'],r['GTEx_variant_ID'],r['GTEx_gene_ID']);assert key not in export;export[key]=raw
checked=set();tissues=['Breast_Mammary_Tissue','Ovary','Prostate','Pancreas','Whole_Blood','Testis']
inputkeys={(v['chromosome'],int(v['position']),v['REF'],v['ALT']) for v in inv}
for tissue in tissues:
    with gzip.open(p/f'reference/GTEx_v8/tissues/{tissue}.v8.signif_variant_gene_pairs.txt.gz','rt') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            if normal.get(r['variant_id']) not in inputkeys:continue
            key=(tissue,r['variant_id'],r['gene_id']);assert key in export and key not in checked
            assert export[key]==r,'Source association record differs';checked.add(key)
assert checked==set(export),'Missing association records'
status=read(p/'analysis/annotation/GTEx/GTEx_variant_status.tsv');assert len(status)==20943
by=defaultdict(list)
for r in rows:by[r['variant_ID']].append(r)
assert {r['variant_ID'] for r in status}==set(inventory)
for r in status:
    rr=by[r['variant_ID']];assert int(r['significant_eQTL_records'])==len(rr)
    assert r['tissues']==';'.join(sorted({x['tissue'] for x in rr}))
    assert r['eGene_IDs']==';'.join(sorted({x['GTEx_gene_ID'] for x in rr}))
summary=read(p/'analysis/annotation/GTEx/GTEx_summary.tsv');tissue_rows=[]
for r in summary:
    ids={v['variant_ID'] for v in inv if v['gene_region']==r['gene_region'] and (r['scope']!='gene_boundaries' or v['within_gene_boundaries']=='1')}
    rr=[x for x in rows if x['variant_ID'] in ids]
    assert [int(r[k]) for k in ['input_variants','matched_variants','significant_association_records','unique_eGene_IDs']]==[len(ids),len({x['variant_ID'] for x in rr}),len(rr),len({x['GTEx_gene_ID'] for x in rr})]
    for tissue in tissues:
        tr=[x for x in rr if x['tissue']==tissue]
        tissue_rows.append([r['gene_region'],r['scope'],tissue,len({x['variant_ID'] for x in tr}),len(tr),len({x['GTEx_gene_ID'] for x in tr})])
base=list(inv[0])+['tissue'];source_fields=list(next(iter(export.values())))
records=[]
numeric={'pval_nominal','slope','slope_se','maf','pval_beta','min_pval_nominal','pval_nominal_threshold'}
integers={'tss_distance','ma_count','ma_samples'}
for r in rows:
    raw=export[r['tissue'],r['GTEx_variant_ID'],r['GTEx_gene_ID']]
    vals=[float(raw[k]) if k in numeric else int(raw[k]) if k in integers else raw[k] for k in source_fields]
    assert all(math.isfinite(v) for v in vals if isinstance(v,float))
    records.append([r[k] for k in base]+vals)
specs=[{'name':'GTEx summary','headers':list(summary[0]),'rows':[[r[k] if k in ('gene_region','scope') else int(r[k]) for k in summary[0]] for r in summary]},
       {'name':'Tissue summary','headers':['gene_region','scope','tissue','matched_variants','significant_association_records','unique_eGene_IDs'],'rows':tissue_rows},
       {'name':'Matched records','headers':base+['GTEx_'+k for k in source_fields],'rows':records}]
(out/'workbook_data.json').write_text(json.dumps(specs))
print(f'PASS: all {len(rows):,} associations independently reconciled to the original six GTEx files and normalised allele keys.')
print('PASS: all 20,943 status rows and four scope summaries reconciled.')
print('Matched variants:',sum(bool(v) for v in by.values()));print('Association records:',len(rows))
print('BRCA2 gene-boundary eGene IDs:',sorted({r['GTEx_gene_ID'] for r in rows if r['gene_region']=='BRCA2' and r['within_gene_boundaries']=='1'}))
