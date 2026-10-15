from pathlib import Path
from collections import defaultdict,Counter
import argparse,csv,gzip,json,re,hashlib,math
ap=argparse.ArgumentParser();ap.add_argument('--project',default='/mnt/c/BRCA_October26');a=ap.parse_args();p=Path(a.project)
out=p/'analysis/annotation/gnomAD';out.mkdir(parents=True,exist_ok=True)
def read(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))
inventory=read(p/'analysis/annotation/input/BRCA_annotation_variant_inventory.tsv')
assert len(inventory)==len({r['variant_ID'] for r in inventory})==20943
keys={}
for r in inventory:
    key=(r['chromosome'].removeprefix('chr'),int(r['position']),r['REF'],r['ALT']);assert key not in keys;keys[key]=r
fingerprints={}
for line in (p/'metadata/gnomAD_regional_files.sha256').read_text().splitlines():
    digest,path=line.split(None,1);fingerprints[Path(path.strip()).name]=digest
groups=['','afr','amr','eas','nfe','sas','fin','asj','ami','mid','remaining']
fields=[];definitions={};matches=[];by=defaultdict(list);sourcecounts=Counter()
for chrom,expected in [('13',519850),('17',574538)]:
    path=out/f'chr{chrom}_smallvariants_normalised.vcf.gz'
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
    assert h.hexdigest()==fingerprints[path.name],'Normalised file fingerprint differs'
    available={};count=0
    with gzip.open(path,'rt') as f:
        for line in f:
            if line.startswith('##INFO='):
                m=re.match(r'##INFO=<ID=([^,]+),Number=([^,]+),Type=([^,]+),Description=(.*)>',line.rstrip())
                if m:available[m[1]]=line.rstrip()
                continue
            if line.startswith('#'):
                if line.startswith('#CHROM'):
                    wanted=[kind+('_'+group if group else '') for group in groups for kind in ['AC','AN','AF']]
                    selected=[x for x in wanted if x in available]
                    assert {'AC','AN','AF'}<=set(selected)
                    if not fields:fields=selected
                    else:assert fields==selected,'Chromosome INFO schemas differ'
                    for k in fields:definitions[k]=available[k]
                continue
            c,pos,vid,ref,alt,qual,filt,info,*_=line.rstrip().split('\t');count+=1
            assert ',' not in alt,'Unexpected multiallelic record'
            key=(c,int(pos),ref,alt)
            if key not in keys:continue
            values=dict(x.split('=',1) for x in info.split(';') if '=' in x)
            for group in groups:
                suffix='_'+group if group else ''
                ac,an,af=[values.get(k+suffix,'.') for k in ('AC','AN','AF')]
                if ac!='.':assert int(ac)>=0
                if an!='.':assert int(an)>=0
                if ac!='.' and an!='.':assert int(ac)<=int(an)
                if af!='.':assert math.isfinite(float(af)) and 0<=float(af)<=1
                if ac!='.' and an!='.' and af!='.' and int(an)>0:
                    assert abs(float(af)-int(ac)/int(an))<=max(1e-7,abs(float(af))*1e-5),'AF inconsistent with AC/AN'
            r={**keys[key],'gnomAD_ID':vid,'gnomAD_FILTER':filt,**{'gnomAD_'+k:values.get(k,'.') for k in fields},'gnomAD_INFO_raw':info}
            matches.append(r);by[r['variant_ID']].append(r)
    assert count==expected,f'Unexpected source record count: {chrom}'
    sourcecounts[chrom]=count;print(f'PASS: chromosome {chrom}: {count:,} source records read.',flush=True)
def save(name,rows,headers):
    with (out/name).open('w',newline='') as f:
        w=csv.DictWriter(f,delimiter='\t',fieldnames=headers);w.writeheader();w.writerows(rows)
headers=list(inventory[0])+['gnomAD_ID','gnomAD_FILTER']+['gnomAD_'+k for k in fields]+['gnomAD_INFO_raw']
save('gnomAD_exact_match_records.tsv',matches,headers)
status=[]
for v in inventory:
    rr=by.get(v['variant_ID'],[]);passed=[r for r in rr if r['gnomAD_FILTER']=='PASS']
    status.append({**v,'matched_records':len(rr),'PASS_records':len(passed),'flagged_or_unfiltered_records':len(rr)-len(passed),'gnomAD_FILTER_labels':';'.join(sorted({r['gnomAD_FILTER'] for r in rr})),'match_status':'PASS_match' if passed else 'flagged_or_unfiltered_match_only' if rr else 'no_exact_match_in_extracted_records'})
save('gnomAD_variant_status.tsv',status,list(status[0]))
summary=[]
for gene in ['BRCA1','BRCA2']:
    for scope in ['gene_boundaries','gene_plus_1Mb_flanks']:
        rr=[r for r in status if r['gene_region']==gene and (scope!='gene_boundaries' or r['within_gene_boundaries']=='1')]
        summary.append({'gene_region':gene,'scope':scope,'input_variants':len(rr),'matched_variants_any_FILTER':sum(int(r['matched_records'])>0 for r in rr),'PASS_matched_variants':sum(int(r['PASS_records'])>0 for r in rr),'flagged_or_unfiltered_only_variants':sum(int(r['matched_records'])>0 and not int(r['PASS_records']) for r in rr),'unmatched_variants':sum(not int(r['matched_records']) for r in rr),'matched_records':sum(int(r['matched_records']) for r in rr)})
save('gnomAD_match_summary.tsv',summary,list(summary[0]))
(out/'gnomAD_frequency_field_definitions.txt').write_text('\n'.join(definitions[k] for k in fields)+'\n')
(out/'gnomAD_matching_policy.txt').write_text('Exact normalised GRCh38 chromosome-position-REF-ALT matching. All source FILTER labels retained; PASS-only frequencies are the primary external context and flagged/unfiltered matches are separate. No matched record does not establish absence or zero frequency. Missing values are not zero. Ancestry labels are gnomAD labels: nfe is non-Finnish European, not the complete 1000 Genomes EUR group. These annotations are external frequency context, not independent cohort replication. Extraction includes a 10 kb boundary buffer; representation shifts beyond extraction are not ruled out.\n')
print((out/'gnomAD_match_summary.tsv').read_text())
print(f'PASS: {len(status):,} input status rows preserved; normalised allele keys, source fingerprints and matched AC/AN/AF values checked.')
print('Matched records:',len(matches));print('Unique matched variants:',len(by))
print('Variants with multiple matched source records:',sum(len(v)>1 for v in by.values()))
print('Missing values retained as missing; unmatched variants are not assigned AF=0.')
print('PASS and flagged/unfiltered records remain distinguishable. Excel summaries are the next step.')
