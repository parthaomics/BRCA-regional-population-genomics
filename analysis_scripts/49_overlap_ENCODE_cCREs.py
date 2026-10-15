from pathlib import Path
from collections import defaultdict,Counter
from bisect import bisect_left
import argparse,csv,json,hashlib

ap=argparse.ArgumentParser();ap.add_argument('--project',default='/mnt/c/BRCA_October26');ap.add_argument('--output',default=None);a=ap.parse_args()
p=Path(a.project);out=Path(a.output) if a.output else p/'analysis/annotation/ENCODE';out.mkdir(parents=True,exist_ok=True)
classes=['PLS','pELS','dELS','CA-CTCF','CA-H3K4me3','CA-TF','CA','TF']
expected=[47532,249464,1469205,126034,79246,26102,245985,105286]
def read(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))
inventory=read(p/'analysis/annotation/input/BRCA_annotation_variant_inventory.tsv')
assert len(inventory)==len({r['variant_ID'] for r in inventory})==20943

# Trim only identical sequence shared by REF and ALT; input alleles are preserved.
def changed_interval(pos,ref,alt):
    start=int(pos)-1
    while ref and alt and ref[0]==alt[0]:
        start+=1;ref=ref[1:];alt=alt[1:]
    while ref and alt and ref[-1]==alt[-1]:ref=ref[:-1];alt=alt[:-1]
    if not ref and alt:return start,start,'insertion_breakpoint'
    if ref and not alt:return start,start+len(ref),'deleted_reference_bases'
    if ref and alt:return start,start+len(ref),'substituted_reference_bases'
    raise ValueError('Non-variant record')

bychr=defaultdict(list);endpoint=defaultdict(lambda:defaultdict(list));ids=set()
for category,n in zip(classes,expected):
    path=p/f'reference/ENCODE_cCRE_RegistryV4/GRCh38-cCREs.{category}.bed';count=0
    with path.open() as f:
        for line in f:
            if not line.strip() or line.startswith(('#','track ','browser ')):continue
            fields=line.rstrip().split('\t');count+=1
            if len(fields)!=6 or fields[5]!=category:raise ValueError('Unexpected BED schema/class')
            chrom,start,end,legacy,identifier,cat=fields;start=int(start);end=int(end)
            if not 0<=start<end:raise ValueError('Invalid cCRE coordinates')
            if chrom not in ('chr13','chr17'):continue
            if identifier in ids:raise ValueError('Repeated cCRE ID across classes on studied chromosomes')
            ids.add(identifier);r=(start,end,legacy,identifier,cat)
            bychr[chrom].append(r);endpoint[chrom][start].append(r);endpoint[chrom][end].append(r)
    if count!=n:raise ValueError('Source record count changed')

indexes={}
for chrom,rr in bychr.items():
    rr.sort();maxend=[];best=-1
    for r in rr:best=max(best,r[1]);maxend.append(best)
    indexes[chrom]=(rr,[r[0] for r in rr],maxend)

def query(index,start,end):
    rr,starts,maxend=index
    # Point insertions require start_cCRE < breakpoint < end_cCRE.
    limit=bisect_left(starts,end if start!=end else start)-1
    result=[]
    while limit>=0 and maxend[limit]>start:
        r=rr[limit]
        if r[1]>start and r[0]<(end if start!=end else start):result.append(r)
        limit-=1
    return sorted(result)

# Coordinate-boundary checks: intervals are 0-based, end-exclusive.
toy=[(100,110,'old','id','PLS')];idx=(toy,[100],[110])
assert query(idx,99,100)==[] and query(idx,100,101)==toy
assert query(idx,110,111)==[] and query(idx,109,110)==toy
assert query(idx,100,100)==[] and query(idx,110,110)==[] and query(idx,105,105)==toy
assert changed_interval(101,'AT','A')==(101,102,'deleted_reference_bases')
assert changed_interval(101,'A','AT')==(101,101,'insertion_breakpoint')

detail=[];boundaries=[];status=[];summary=[];classcounts=Counter();counts=Counter()
base=['gene_region','variant_ID','chromosome','position','REF','ALT','within_gene_boundaries']
extra=['changed_start_0based','changed_end_0based','changed_interval_type','cCRE_start_0based','cCRE_end_0based','cCRE_legacy_ID','cCRE_ID','cCRE_class']
for i,v in enumerate(inventory):
    chrom='chr'+v['chromosome'];pos=int(v['position']);start,end,kind=changed_interval(pos,v['REF'],v['ALT']);index=indexes[chrom]
    primary=query(index,start,end);anchor=query(index,pos-1,pos-1+len(v['REF']))
    contact=sorted(endpoint[chrom].get(start,[])) if start==end else []
    # Independent direct-scan checks distributed across the input.
    if i%500==0:
        brute=sorted(r for r in index[0] if r[0]<(end if start!=end else start) and r[1]>start)
        assert primary==brute,'Interval-query mismatch'
        bruteanchor=sorted(r for r in index[0] if r[0]<pos-1+len(v['REF']) and r[1]>pos-1)
        assert anchor==bruteanchor,'REF-span query mismatch'
    for target,rs in [(detail,primary),(boundaries,contact)]:
        for r in rs:target.append({**{h:v[h] for h in base},'changed_start_0based':start,'changed_end_0based':end,'changed_interval_type':kind,'cCRE_start_0based':r[0],'cCRE_end_0based':r[1],'cCRE_legacy_ID':r[2],'cCRE_ID':r[3],'cCRE_class':r[4]})
    cats=sorted({r[4] for r in primary});primary_ids={r[3] for r in primary};anchor_ids={r[3] for r in anchor}
    status.append({**{h:v[h] for h in base},'changed_start_0based':start,'changed_end_0based':end,'changed_interval_type':kind,'primary_cCRE_overlap':int(bool(primary)),'primary_cCRE_records':len(primary),'primary_cCRE_classes':';'.join(cats),'primary_cCRE_IDs':';'.join(sorted(primary_ids)),'REF_span_overlap':int(bool(anchor)),'REF_span_cCRE_records':len(anchor),'REF_span_cCRE_IDs':';'.join(sorted(anchor_ids)),'insertion_boundary_contacts':len(contact),'insertion_boundary_cCRE_IDs':';'.join(sorted(r[3] for r in contact)),'primary_REF_span_ID_sets_differ':int(primary_ids!=anchor_ids)})
    scopes=['gene_plus_1Mb_flanks']+(['gene_boundaries'] if v['within_gene_boundaries']=='1' else [])
    for scope in scopes:
        k=(v['gene_region'],scope);counts[k,'input']+=1;counts[k,'primary']+=bool(primary);counts[k,'records']+=len(primary);counts[k,'REF_span']+=bool(anchor);counts[k,'boundaries']+=bool(contact);counts[k,'different']+=primary_ids!=anchor_ids
        for cat in cats:classcounts[v['gene_region'],scope,cat]+=1

for gene in ['BRCA1','BRCA2']:
    for scope in ['gene_boundaries','gene_plus_1Mb_flanks']:
        k=(gene,scope);summary.append([gene,scope,counts[k,'input'],counts[k,'primary'],counts[k,'input']-counts[k,'primary'],counts[k,'records'],counts[k,'REF_span'],counts[k,'boundaries'],counts[k,'different']])
sumheads=['gene_region','scope','input_variants','primary_overlap_variants','primary_nonoverlap_variants','primary_overlap_records','REF_span_overlap_variants','insertion_boundary_contact_variants','primary_REF_span_ID_sets_differ_variants']
tables=[('ENCODE summary',sumheads,summary),('ENCODE classes',['gene_region','scope','cCRE_class','unique_primary_overlap_variants'],[[g,s,c,classcounts[g,s,c]] for g in ['BRCA1','BRCA2'] for s in ['gene_boundaries','gene_plus_1Mb_flanks'] for c in classes])]
for name,rr,heads in [('ENCODE overlap records',detail,base+extra),('ENCODE boundary contacts',boundaries,base+extra),('ENCODE variant status',status,list(status[0]))]:tables.append((name,heads,[[r[h] for h in heads] for r in rr]))
for name,heads,rr in tables:
    with (out/(name.replace(' ','_')+'.tsv')).open('w',newline='') as f:w=csv.writer(f,delimiter='\t');w.writerow(heads);w.writerows(rr)
(out/'workbook_additions.json').write_text(json.dumps([{'name':name,'headers':h,'rows':rr} for name,h,rr in tables]),encoding='utf-8')
(out/'overlap_policy.txt').write_text('Primary: trim shared prefix/suffix; overlap altered reference interval (0-based, end-exclusive). Pure insertion: breakpoint strictly inside cCRE. Insertion contacts at start/end boundaries are reported separately and excluded from primary overlaps. Sensitivity: full original REF span, including unchanged padding. Spatial overlaps are candidate annotations, not evidence of regulatory function, tissue activity or a BRCA target gene. Gene and extended scopes overlap; class counts may overlap per variant.\n')
print('\t'.join(sumheads))
for r in summary:print('\t'.join(map(str,r)))
print('PASS: source schemas/counts, cCRE IDs, coordinate-boundary tests and independent interval-query checks.')
print('All 20,943 variants retained in ENCODE variant status.')
print('Insertions at cCRE boundaries are reported separately, not counted as primary overlaps.')
print('Class counts are non-exclusive across variants; gene and extended scopes overlap.')
print('Output:',out)
