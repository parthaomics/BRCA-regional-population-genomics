from pathlib import Path
from collections import Counter,defaultdict
import csv,gzip,hashlib,json,math,subprocess

p=Path('/mnt/c/BRCA_October26')
out=p/'analysis/annotation/GTEx';out.mkdir(parents=True,exist_ok=True)
tissues=['Breast_Mammary_Tissue','Ovary','Prostate','Pancreas','Whole_Blood','Testis']
def read(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))
inventory=read(p/'analysis/annotation/input/BRCA_annotation_variant_inventory.tsv')
assert len(inventory)==len({r['variant_ID'] for r in inventory})==20943
keys={}
for r in inventory:
    key=(r['chromosome'].removeprefix('chr'),int(r['position']),r['REF'],r['ALT'])
    assert key not in keys
    keys[key]=r
expected={}
for line in (p/'metadata/GTEx_v8_tissue_files.sha256').read_text().splitlines():
    digest,path=line.split(None,1);expected[Path(path.strip()).name]=digest
variants={};columns={}
for tissue in tissues:
    path=p/f'reference/GTEx_v8/tissues/{tissue}.v8.signif_variant_gene_pairs.txt.gz'
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    assert h.hexdigest()==expected[path.name],f'Source fingerprint changed: {tissue}'
    with gzip.open(path,'rt') as f:
        reader=csv.DictReader(f,delimiter='\t');columns[tissue]=reader.fieldnames
        for r in reader:
            chrom,pos,ref,alt,build=r['variant_id'].split('_')
            assert build=='b38'
            if chrom not in ('chr13','chr17'):continue
            assert set(ref+alt)<=set('ACGT'),f'Non-sequence allele: {r["variant_id"]}'
            variants[r['variant_id']]=(chrom.removeprefix('chr'),int(pos),ref,alt)
print(f'Unique GTEx variants on chromosomes 13/17: {len(variants):,}',flush=True)
assert variants
vcf=out/'GTEx_chr13_chr17_sites.vcf'
with vcf.open('w') as f:
    f.write('##fileformat=VCFv4.2\n##contig=<ID=13,length=114364328>\n##contig=<ID=17,length=83257441>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
    for vid,(chrom,pos,ref,alt) in sorted(variants.items(),key=lambda x:(int(x[1][0]),x[1][1],x[0])):
        f.write(f'{chrom}\t{pos}\t{vid}\t{ref}\t{alt}\t.\t.\t.\n')
ref=(p/'metadata/VEP116_fresh_reference_path.txt').read_text().strip()
normal=out/'GTEx_chr13_chr17_normalised.vcf.gz'
subprocess.run(['bcftools','norm','-f',ref,'-c','e','-Oz','-o',str(normal),str(vcf)],check=True)
mapping={};matched_keys=defaultdict(set)
with gzip.open(normal,'rt') as f:
    for line in f:
        if line.startswith('#'):continue
        c,pos,vid,r,a,*_=line.rstrip().split('\t')
        assert vid in variants and vid not in mapping
        key=(c,int(pos),r,a);mapping[vid]=key
        if key in keys:matched_keys[key].add(vid)
assert len(mapping)==len(variants),'Normalisation lost GTEx variants'
matches=[];seen=set()
for tissue in tissues:
    with gzip.open(p/f'reference/GTEx_v8/tissues/{tissue}.v8.signif_variant_gene_pairs.txt.gz','rt') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            key=mapping.get(r['variant_id'])
            if key not in keys:continue
            v=keys[key];prob=float(r['pval_nominal']);slope=float(r['slope'])
            assert 0<=prob<=1 and math.isfinite(slope)
            pair=(tissue,r['variant_id'],r['gene_id']);assert pair not in seen,'Duplicate association record';seen.add(pair)
            matches.append({**v,'tissue':tissue,'GTEx_variant_ID':r['variant_id'],'GTEx_gene_ID':r['gene_id'],'pval_nominal':prob,'slope':slope,'GTEx_source_record_JSON':json.dumps(r,sort_keys=True)})
def save(name,headers,rows):
    with (out/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=headers,delimiter='\t');w.writeheader();w.writerows(rows)
matchheaders=list(inventory[0])+['tissue','GTEx_variant_ID','GTEx_gene_ID','pval_nominal','slope','GTEx_source_record_JSON']
save('GTEx_matched_records.tsv',matchheaders,matches)
by=defaultdict(list)
for r in matches:by[r['variant_ID']].append(r)
status=[]
for v in inventory:
    rr=by[v['variant_ID']]
    status.append({**v,'significant_eQTL_records':len(rr),'tissues':';'.join(sorted({r['tissue'] for r in rr})),'eGene_IDs':';'.join(sorted({r['GTEx_gene_ID'] for r in rr})),'match_status':'significant_record_matched' if rr else 'no_significant_record_in_selected_tissues'})
save('GTEx_variant_status.tsv',list(status[0]),status)
summary=[]
for gene in ['BRCA1','BRCA2']:
    for scope in ['gene_boundaries','gene_plus_1Mb_flanks']:
        vs=[v for v in inventory if v['gene_region']==gene and (scope!='gene_boundaries' or v['within_gene_boundaries']=='1')]
        ids={v['variant_ID'] for v in vs};rr=[r for r in matches if r['variant_ID'] in ids]
        summary.append({'gene_region':gene,'scope':scope,'input_variants':len(vs),'matched_variants':len({r['variant_ID'] for r in rr}),'significant_association_records':len(rr),'unique_eGene_IDs':len({r['GTEx_gene_ID'] for r in rr})})
save('GTEx_summary.tsv',list(summary[0]),summary)
print((out/'GTEx_summary.tsv').read_text())
print('PASS: source fingerprints, REF normalisation, exact allele keys, source record uniqueness and all 20,943 status rows checked.')
print('GTEx significance is inherited from the downloaded significant-association files; no new nominal-P threshold applied.')
print('No matched significant record does not establish absence of an eQTL or absence of testing.')
print('Slope is retained for the GTEx ALT allele; alleles were not swapped.')
print('Output:',out)
