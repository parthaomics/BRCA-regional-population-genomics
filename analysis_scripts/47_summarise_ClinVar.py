from pathlib import Path
import csv,gzip,collections,json,argparse
ap=argparse.ArgumentParser();ap.add_argument('--project',default='/mnt/c/BRCA_October26');ap.add_argument('--output',default=None);args=ap.parse_args()
p=Path(args.project); out=Path(args.output) if args.output else p/'analysis/annotation/ClinVar_summary';out.mkdir(parents=True,exist_ok=True)
def read(path):
    with path.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter='\t'))
src=p/'analysis/annotation/ClinVar';matches=read(src/'ClinVar_exact_match_records.tsv');status=read(src/'ClinVar_match_status_all_variants.tsv');summary=read(src/'ClinVar_match_summary.tsv')
inv=read(p/'analysis/annotation/input/BRCA_annotation_variant_inventory.tsv')
def key(r):return (r['chromosome'],int(r['position']),r['REF'],r['ALT'])
ii={key(r):r for r in inv};ids={r['variant_ID']:r for r in inv}
assert len(ii)==len(inv)==len(status)==20943
expected=collections.Counter()
with gzip.open(src/'ClinVar_small_variants_normalised.vcf.gz','rt') as f:
    for line in f:
        if line.startswith('#'):continue
        a=line.rstrip().split('\t');k=(a[0].removeprefix('chr'),int(a[1]),a[3],a[4])
        if k in ii:expected[(ii[k]['variant_ID'],a[2],a[7])]+=1
actual=collections.Counter((r['variant_ID'],r['ClinVar_variation_ID'],r['ClinVar_INFO_raw']) for r in matches)
assert actual==expected,'ClinVar record export mismatch'
by=collections.defaultdict(list)
for r in matches:
    assert key(r) in ii and ids[r['variant_ID']]['within_gene_boundaries']==r['within_gene_boundaries']
    info=dict(x.split('=',1) for x in r['ClinVar_INFO_raw'].split(';') if '=' in x)
    for h in ['ALLELEID','CLNSIG','CLNREVSTAT','CLNDN','CLNDISDB','CLNSIGCONF','CLNSIGINCL','CLNHGVS','GENEINFO','ORIGIN']:assert r[h]==info.get(h,''),'INFO field mismatch'
    by[r['variant_ID']].append(r)
for r in status:
    assert r['variant_ID'] in ids and key(r)==key(ids[r['variant_ID']])
    assert int(r['matched_records'])==len(by[r['variant_ID']])
    assert int(r['exact_match'])==bool(by[r['variant_ID']])
assert len({r['variant_ID'] for r in status})==20943
cats=collections.Counter()
for s in summary:
    rr=[r for r in inv if r['gene_region']==s['gene_region'] and (s['scope']=='gene_plus_1Mb_flanks' or r['within_gene_boundaries']=='1')]
    n=sum(bool(by[r['variant_ID']]) for r in rr)
    assert [len(rr),n,len(rr)-n,sum(len(by[r['variant_ID']]) for r in rr)]==[int(s[h]) for h in ['input_variants','matched_variants','unmatched_variants','matched_records']]
    for r in rr:
        for label in {x['CLNSIG'] or '(no germline classification)' for x in by[r['variant_ID']]}:cats[s['gene_region'],s['scope'],label]+=1
classrows=[[g,scope,label,n] for (g,scope,label),n in sorted(cats.items())]
with (out/'ClinVar_classification_summary.tsv').open('w',newline='') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['gene_region','scope','reported_germline_classification','unique_variants']);w.writerows(classrows)
extra=[]
for name,rr in [('ClinVar summary',summary),('ClinVar matched records',matches)]:
    heads=list(rr[0]);num={'position','chromosome','within_gene_boundaries','input_variants','matched_variants','unmatched_variants','matched_records'}
    vals=[[int(r[h]) if h in num else r[h] for h in heads] for r in rr]
    assert all(not isinstance(v,str) or len(v)<=32767 for r in vals for v in r)
    extra.append({'name':name,'headers':heads,'rows':vals})
extra.append({'name':'ClinVar classifications','headers':['gene_region','scope','reported_germline_classification','unique_variants'],'rows':classrows})
(out/'workbook_additions.json').write_text(json.dumps({'tables':extra,'status':{r['variant_ID']:[int(r['exact_match']),int(r['matched_records']),';'.join(sorted({m['ClinVar_variation_ID'] for m in by[r['variant_ID']]}))] for r in status}},ensure_ascii=False),encoding='utf-8')
print('PASS: all exported ClinVar records independently reconciled to the normalised VCF.')
print('PASS: all 20,943 status rows, allele identities and reported INFO fields verified.')
print('Matched unique variants:',len(by)-sum(not rr for rr in by.values()))
print('ClinVar classification counts (exact aggregate labels; overlapping scopes):')
for r in classrows:print('\t'.join(map(str,r)))
