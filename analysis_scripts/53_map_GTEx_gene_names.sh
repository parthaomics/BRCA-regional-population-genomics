#!/usr/bin/env bash
set -euo pipefail
cd /mnt/c/BRCA_October26
mkdir -p reference/GENCODE_v26 metadata logs analysis/annotation/GTEx
exec > >(tee logs/53_map_GTEx_gene_names.log) 2>&1
URL='https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_26/gencode.v26.annotation.gtf.gz'
FILE='reference/GENCODE_v26/gencode.v26.annotation.gtf.gz'
wget --continue --tries=5 --timeout=90 -O "$FILE" "$URL"
gzip -t "$FILE"
sha256sum "$FILE" > metadata/GENCODE_v26_annotation.sha256
printf '%s\n' "$URL" > metadata/GENCODE_v26_annotation_URL.txt
date -u '+%Y-%m-%dT%H:%M:%SZ' > metadata/GENCODE_v26_download_UTC.txt

python3 - <<'PY'
from pathlib import Path
from collections import defaultdict,Counter
import csv,gzip,re,json
p=Path('/mnt/c/BRCA_October26');out=p/'analysis/annotation/GTEx'
def read(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))
rows=read(out/'GTEx_matched_records.tsv');assert len(rows)==25880
wanted={r['GTEx_gene_ID'] for r in rows};genes=defaultdict(list);headers=[]
with gzip.open(p/'reference/GENCODE_v26/gencode.v26.annotation.gtf.gz','rt') as f:
    for line in f:
        if line.startswith('#'):headers.append(line.rstrip());continue
        c=line.rstrip().split('\t')
        if len(c)!=9:raise ValueError('Unexpected GTF structure')
        if c[2]!='gene':continue
        attr=dict(re.findall(r'(\w+) "([^"]*)";',c[8]))
        if attr.get('gene_id') not in wanted:continue
        assert attr.get('gene_name') and attr.get('gene_type')
        genes[attr['gene_id']].append({'GENCODE_gene_name':attr['gene_name'],'GENCODE_gene_type':attr['gene_type'],'GENCODE_chromosome':c[0],'GENCODE_start_1based':c[3],'GENCODE_end_1based':c[4],'GENCODE_strand':c[6]})
assert any('version 26' in h.lower() for h in headers),'GENCODE release header not verified'
(p/'metadata/GENCODE_v26_GTF_header.txt').write_text('\n'.join(headers)+'\n')
extra=['GENCODE_gene_name','GENCODE_gene_type','GENCODE_chromosome','GENCODE_start_1based','GENCODE_end_1based','GENCODE_strand','gene_mapping_status','BRCA_target']
mapping=[]
for gid in sorted(wanted):
    matches=genes[gid]
    status='exact_versioned_gene_ID' if len(matches)==1 else ('unresolved' if not matches else 'ambiguous')
    info=matches[0] if len(matches)==1 else {k:'' for k in extra[:6]}
    stable=gid.split('.')[0]
    target={'ENSG00000012048':'BRCA1','ENSG00000139618':'BRCA2'}.get(stable,'other_gene')
    if target!='other_gene' and len(matches)==1:assert info['GENCODE_gene_name']==target
    mapping.append({'GTEx_gene_ID':gid,**info,'gene_mapping_status':status,'BRCA_target':target})
byid={r['GTEx_gene_ID']:r for r in mapping}
annotated=[]
for r in rows:annotated.append({**r,**{k:byid[r['GTEx_gene_ID']][k] for k in extra}})
assert all(all(a[k]==b[k] for k in b) for a,b in zip(annotated,rows)),'Original association values changed'
def save(name,rr,heads):
    with (out/name).open('w',newline='') as f:
        w=csv.DictWriter(f,delimiter='\t',fieldnames=heads);w.writeheader();w.writerows(rr)
save('GTEx_gene_name_mapping.tsv',mapping,list(mapping[0]))
save('GTEx_matched_records_gene_names.tsv',annotated,list(annotated[0]))
summary=[]
for gene in ['BRCA1','BRCA2']:
    for scope in ['gene_boundaries','gene_plus_1Mb_flanks']:
        for target in ['BRCA1','BRCA2','other_gene']:
            rr=[r for r in annotated if r['gene_region']==gene and r['BRCA_target']==target and (scope!='gene_boundaries' or r['within_gene_boundaries']=='1')]
            summary.append({'gene_region':gene,'scope':scope,'eGene_target':target,'matched_variants':len({r['variant_ID'] for r in rr}),'association_records':len(rr),'unique_eGene_IDs':len({r['GTEx_gene_ID'] for r in rr}),'tissues':';'.join(sorted({r['tissue'] for r in rr}))})
save('GTEx_BRCA_target_summary.tsv',summary,list(summary[0]))
print('Gene-ID mapping:',dict(Counter(r['gene_mapping_status'] for r in mapping)))
print((out/'GTEx_BRCA_target_summary.tsv').read_text())
print('PASS: GENCODE v26 header and exact versioned IDs checked; all 25,880 original association records preserved.')
print('Unresolved or ambiguous IDs retain blank names; no silent gene-version fallback.')
print('Gene names are GENCODE v26 labels, not necessarily current HGNC symbols.')
print('Gzip integrity and local SHA256 recorded; no published checksum verification claimed.')
print('Gene-boundary and extended-region scopes overlap. Target counts can overlap across variants.')
print('Excel gene-name update is the next step after reviewing this output.')
PY
