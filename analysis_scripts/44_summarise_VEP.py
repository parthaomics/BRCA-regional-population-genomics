from pathlib import Path
import csv, collections, json, re, hashlib, argparse

ap=argparse.ArgumentParser()
ap.add_argument('--project',default='/mnt/c/BRCA_October26')
ap.add_argument('--output',default=None)
args=ap.parse_args()
p=Path(args.project)
out=Path(args.output) if args.output else p/'analysis/annotation/VEP_summary'
out.mkdir(parents=True,exist_ok=True)
vcf=p/'analysis/annotation/VEP/BRCA_regions_VEP116_GRCh38.vcf'
inventory=p/'analysis/annotation/input/BRCA_annotation_variant_inventory.tsv'
with inventory.open() as f:
    inv={r['variant_ID']:r for r in csv.DictReader(f,delimiter='\t')}
if len(inv)!=20943: raise ValueError('Inventory count mismatch')
rank={'HIGH':0,'MODERATE':1,'LOW':2,'MODIFIER':3}
rows=[]; coverage=collections.Counter(); terms=collections.Counter(); impacts=collections.Counter(); canonical_terms=collections.Counter(); seen=set(); fields=None
headers=[]
def union(rr,key,split=None):
    v=set()
    for r in rr:
        if r.get(key): v.update(r[key].split(split) if split else [r[key]])
    return ';'.join(sorted(v))
with vcf.open() as f:
    for line in f:
        if line.startswith('#'):
            if line.startswith('##'): headers.append(line.rstrip())
            if line.startswith('##INFO=<ID=CSQ,'):
                fields=re.search(r'Format: ([^\"]+)',line).group(1).split('|')
            continue
        a=line.rstrip().split('\t'); vid=a[2]
        if vid in seen or vid not in inv: raise ValueError('Unexpected/duplicate ID '+vid)
        seen.add(vid); src=inv[vid]
        if (a[0],a[1],a[3],a[4])!=(src['chromosome'],src['position'],src['REF'],src['ALT']): raise ValueError('Identity mismatch')
        info=dict(x.split('=',1) for x in a[7].split(';') if '=' in x)
        cs=[]
        for item in info['CSQ'].split(','):
            vals=item.split('|')
            if len(vals)!=len(fields): raise ValueError('CSQ field count mismatch '+vid)
            r=dict(zip(fields,vals))
            if r['ALLELE_NUM']!='1': raise ValueError('Unexpected allele number')
            cs.append(r)
        tr=[r for r in cs if r['Feature_type']=='Transcript']
        can=[r for r in tr if r['CANONICAL']=='YES']
        gene=src['gene_region']; membership=int(src['within_gene_boundaries'])
        scopes=['gene_plus_1Mb_flanks']+(['gene_boundaries'] if membership else [])
        highest=min((r['IMPACT'] for r in cs),key=lambda x:rank[x])
        for scope in scopes:
            k=(gene,scope)
            coverage[k,'variants']+=1; coverage[k,'consequence_records']+=len(cs)
            coverage[k,'transcript_records']+=len(tr); coverage[k,'canonical_records']+=len(can)
            coverage[k,'variants_with_canonical']+=bool(can)
            for r in cs: coverage[k,'feature_'+(r['Feature_type'] or 'unassigned')]+=1
            impacts[gene,scope,highest]+=1
            for term in {t for r in cs for t in r['Consequence'].split('&')}: terms[gene,scope,term]+=1
            for term in {t for r in can for t in r['Consequence'].split('&')}: canonical_terms[gene,scope,term]+=1
        rows.append([gene,int(a[0]),int(a[1]),vid,a[3],a[4],membership,src['variant_type'],len(cs),len(tr),len(can),highest,union(cs,'Consequence','&'),union(cs,'SYMBOL'),union(cs,'Gene'),union(cs,'Feature_type'),union(tr,'Feature'),union(can,'Feature'),union(can,'Consequence','&'),union(cs,'Existing_variation','&'),union(cs,'CLIN_SIG','&'),union(cs,'gnomADg_AF')])
if seen!=set(inv): raise ValueError('Missing input variants')
if sum(r[8] for r in rows)!=370681: raise ValueError('Unexpected consequence record total')
variant_heads=['gene_region','chromosome','position','variant_ID','REF','ALT','within_gene_boundaries','variant_type','consequence_records','transcript_records','canonical_transcript_records','highest_VEP_impact_any_feature','all_consequence_terms','annotated_gene_symbols','annotated_gene_IDs','feature_types','transcript_IDs','canonical_transcript_IDs','canonical_consequence_terms','cache_existing_variant_IDs','cache_clinical_significance','cache_gnomAD_genome_AF_values']
cov_heads=['gene_region','scope','variants','consequence_records','transcript_records','canonical_transcript_records','variants_with_canonical_transcript','variants_without_canonical_transcript']
cov_rows=[]
for g in ['BRCA1','BRCA2']:
    for scope in ['gene_boundaries','gene_plus_1Mb_flanks']:
        k=(g,scope); n=coverage[k,'variants']; can=coverage[k,'variants_with_canonical']
        cov_rows.append([g,scope,n,coverage[k,'consequence_records'],coverage[k,'transcript_records'],coverage[k,'canonical_records'],can,n-can])
feature_rows=[[g,s,feat.removeprefix('feature_'),n] for ((g,s),feat),n in sorted(coverage.items()) if feat.startswith('feature_')]
term_rows=[[g,s,t,n] for (g,s,t),n in sorted(terms.items())]
impact_rows=[[g,s,impact,impacts[g,s,impact]] for g in ['BRCA1','BRCA2'] for s in ['gene_boundaries','gene_plus_1Mb_flanks'] for impact in rank]
can_rows=[[g,s,t,n] for (g,s,t),n in sorted(canonical_terms.items())]
tables=[('Coverage',cov_heads,cov_rows),('Impact', ['gene_region','scope','highest_VEP_impact','unique_variants'],impact_rows),('Consequences',['gene_region','scope','consequence_term','unique_variants'],term_rows),('Feature records',['gene_region','scope','feature_type','consequence_records'],feature_rows),('Canonical terms',['gene_region','scope','consequence_term','unique_variants'],can_rows),('Variant inventory',variant_heads,rows)]
for name,h,rr in tables:
    with (out/(name.replace(' ','_')+'.tsv')).open('w',newline='',encoding='utf-8') as f:
        writer=csv.writer(f,delimiter='\t'); writer.writerow(h);writer.writerows(rr)
for g,s,_,_,_,_,_,_ in cov_rows:
    if sum(impacts[g,s,i] for i in rank)!=coverage[(g,s),'variants']: raise ValueError('Impact totals mismatch')
for rr in rows:
    if any(isinstance(v,str) and len(v)>32767 for v in rr): raise ValueError('Excel cell size exceeded')
(out/'workbook_data.json').write_text(json.dumps([{'name':n,'headers':h,'rows':rr} for n,h,rr in tables],ensure_ascii=False),encoding='utf-8')
(out/'VEP_source_headers.txt').write_text('\n'.join(headers),encoding='utf-8')
(out/'source_SHA256.txt').write_text('\n'.join(f'{hashlib.file_digest(fp.open("rb"),"sha256").hexdigest()}  {fp}' for fp in [vcf,inventory]),encoding='utf-8')
print('gene_region\tscope\tvariants\tconsequence_records\ttranscript_records\tcanonical_records\tvariants_with_canonical\tvariants_without_canonical')
for rr in cov_rows: print('\t'.join(map(str,rr)))
print('PASS: inventory identities, CSQ schema, allele numbers and exclusive impact totals checked.')
print('Consequence terms are non-exclusive: a variant may appear under several terms.')
print('Canonical annotations are retained per gene/transcript, not forced to one per variant.')
print('Cache clinical/frequency annotations are not independent exact-match database validations.')
print('Output:',out)
