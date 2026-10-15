from pathlib import Path
from collections import Counter
import argparse,csv,gzip,json,hashlib
ap=argparse.ArgumentParser();ap.add_argument('--project',default='/mnt/c/BRCA_October26');ap.add_argument('--output');a=ap.parse_args()
p=Path(a.project);out=Path(a.output) if a.output else p/'analysis/annotation/gnomAD_summary';out.mkdir(parents=True,exist_ok=True)
def read(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))
base=p/'analysis/annotation/gnomAD';rows=read(base/'gnomAD_exact_match_records.tsv');status=read(base/'gnomAD_variant_status.tsv');summary=read(base/'gnomAD_match_summary.tsv')
inv=read(p/'analysis/annotation/input/BRCA_annotation_variant_inventory.tsv');inventory={r['variant_ID']:r for r in inv};assert len(inv)==20943
expected={r['variant_ID']:r for r in rows};assert len(rows)==len(expected)==20926
keys={(r['chromosome'],int(r['position']),r['REF'],r['ALT']):r for r in rows};checked=set()
for chrom in ('13','17'):
    with gzip.open(base/f'chr{chrom}_smallvariants_normalised.vcf.gz','rt') as f:
        for line in f:
            if line.startswith('#'):continue
            c,pos,vid,ref,alt,qual,filt,info,*_=line.rstrip().split('\t');key=(c,int(pos),ref,alt)
            if key not in keys:continue
            r=keys[key];assert key not in checked;checked.add(key)
            assert r['gnomAD_ID']==vid and r['gnomAD_FILTER']==filt and r['gnomAD_INFO_raw']==info
            values=dict(x.split('=',1) for x in info.split(';') if '=' in x)
            assert all(r[k]==values.get(k[7:],'.') for k in r if k.startswith('gnomAD_') and k not in ('gnomAD_ID','gnomAD_FILTER','gnomAD_INFO_raw'))
assert checked==set(keys),'Missing matched source records'
assert len(status)==len({r['variant_ID'] for r in status})==20943
for s in status:
    assert all(s[k]==v for k,v in inventory[s['variant_ID']].items())
    r=expected.get(s['variant_ID']);assert int(s['matched_records'])==int(r is not None)
    assert int(s['PASS_records'])==int(r is not None and r['gnomAD_FILTER']=='PASS')
for s in summary:
    rr=[r for r in status if r['gene_region']==s['gene_region'] and (s['scope']!='gene_boundaries' or r['within_gene_boundaries']=='1')]
    counts=[len(rr),sum(int(r['matched_records'])>0 for r in rr),sum(int(r['PASS_records'])>0 for r in rr),sum(int(r['matched_records'])>0 and int(r['PASS_records'])==0 for r in rr),sum(int(r['matched_records'])==0 for r in rr),sum(int(r['matched_records']) for r in rr)]
    assert [int(s[k]) for k in list(s)[2:]]==counts
# AF and AN for every ancestry selected in step 57; global AC also retained.
fields=[k for k in rows[0] if k.startswith(('gnomAD_AF','gnomAD_AN')) or k=='gnomAD_AC']
identity=['gene_region','variant_ID','chromosome','position','REF','ALT','within_gene_boundaries','gnomAD_FILTER']
records=[[r[k] for k in identity]+[None if r[k]=='.' else float(r[k]) if k.startswith('gnomAD_AF') else int(r[k]) for k in fields] for r in rows]
quality=[]
for gene in ['BRCA1','BRCA2']:
    for scope in ['gene_boundaries','gene_plus_1Mb_flanks']:
        rr=[r for r in rows if r['gene_region']==gene and (scope!='gene_boundaries' or r['within_gene_boundaries']=='1')]
        quality.extend([gene,scope,filt,n] for filt,n in sorted(Counter(r['gnomAD_FILTER'] for r in rr).items()))
unmatched=[inventory[s['variant_ID']] for s in status if not int(s['matched_records'])]
specs=[{'name':'Match summary','headers':list(summary[0]),'rows':[[r[k] if k in ('gene_region','scope') else int(r[k]) for k in summary[0]] for r in summary]},
       {'name':'Matched frequencies','headers':identity+fields,'rows':records},
       {'name':'Quality labels','headers':['gene_region','scope','gnomAD_FILTER','matched_variants'],'rows':quality},
       {'name':'Unmatched variants','headers':list(inv[0]),'rows':[[r[k] for k in inv[0]] for r in unmatched]}]
(out/'workbook_data.json').write_text(json.dumps(specs))
print('PASS: all 20,926 match records independently reconciled to normalised gnomAD VCF records and INFO fields.')
print('PASS: all 20,943 status rows and four scope summaries checked.')
print('PASS matches:',sum(r['gnomAD_FILTER']=='PASS' for r in rows));print('Flagged-only matches:',sum(r['gnomAD_FILTER']!='PASS' for r in rows));print('Unmatched:',len(unmatched))
