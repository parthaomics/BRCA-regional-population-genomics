from pathlib import Path
import argparse,csv,hashlib,json,re

parser=argparse.ArgumentParser()
parser.add_argument('--project',default='/mnt/c/BRCA_October26')
parser.add_argument('--stage',choices=['prepare','verify'],required=True)
parser.add_argument('--out',default=None)
args=parser.parse_args();p=Path(args.project)
out=Path(args.out) if args.out else p/'analysis/ML/genotypes'
out.mkdir(parents=True,exist_ok=True)
def read(path,prefix='#'):
    with path.open() as f:
        for line in f:
            if line.startswith(prefix):header=line.split();break
        else:raise ValueError(f'Header absent: {path}')
        rows=[]
        for line in f:
            if not line.strip() or line.startswith('#'):continue
            vals=line.split()
            if len(vals)!=len(header):raise ValueError(f'Column mismatch: {path}')
            rows.append(dict(zip(header,vals)))
    return rows
def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(8*1024*1024),b''):h.update(chunk)
    return h.hexdigest()
splitpath=p/'metadata/ML/splits/sample_split_assignments.tsv'
with splitpath.open(newline='') as f:split=list(csv.DictReader(f,delimiter='\t'))
split_by_id={r['IID']:r for r in split}
if len(split)!=2503 or len(split_by_id)!=2503:raise ValueError('Invalid split identities')
if sum(r['PARTITION']=='train' for r in split)!=2002 or sum(r['PARTITION']=='test' for r in split)!=501:raise ValueError('Unexpected frozen split counts')
gene_ids=set()
for gene in ['BRCA1','BRCA2']:
    gene_ids.update(r['ID'] for r in read(p/f'analysis/regions/{gene}_gene.pvar','#CHROM'))
sources={str(splitpath):sha(splitpath)}
summary=[]
for dataset,nvariants in [('gene',877),('flank1Mb',20943)]:
    source=p/f'analysis/PCA/combined_{dataset}'
    variants=read(Path(str(source)+'.pvar'),'#CHROM')
    samples=read(Path(str(source)+'.psam'))
    ids=[r['IID'] for r in samples]
    if len(variants)!=nvariants or len({r['ID'] for r in variants})!=nvariants:raise ValueError('Unexpected variant inventory')
    if len(ids)!=2503 or set(ids)!=set(split_by_id):raise ValueError('Sample/split mismatch')
    for r in samples:
        if r.get('#FID',r.get('FID','0'))!=split_by_id[r['IID']]['FID']:raise ValueError('FID mismatch')
    expected=[f"{r['ID']}_{r['ALT']}" for r in variants]
    for r in variants:
        if ',' in r['ALT'] or r['ID']!=f"{r['#CHROM']}:{r['POS']}:{r['REF']}:{r['ALT']}":raise ValueError('Unexpected allele identity')
    for suffix in ['.pgen','.pvar','.psam']:
        file=Path(str(source)+suffix);sources[str(file)]=sha(file)
    base=out/f'combined_{dataset}_ALT'
    buckets={}
    for r in variants:
        kind='SNP' if len(r['REF'])==len(r['ALT'])==1 else 'indel_or_complex'
        buckets.setdefault((r['#CHROM'],kind),[]).append(r['ID'])
    pilot_ids=set()
    for bucket in buckets.values():pilot_ids.update(bucket[:2]+bucket[-2:])
    pilot_ids=[r['ID'] for r in variants if r['ID'] in pilot_ids]
    if args.stage=='prepare':
        with Path(str(base)+'.export_alleles.txt').open('w') as f:
            for r in variants:f.write(f"{r['ID']}\t{r['ALT']}\n")
        with Path(str(base)+'.pilot_ids.txt').open('w') as f:f.write('\n'.join(pilot_ids)+'\n')
        with Path(str(base)+'.features.tsv').open('w',newline='') as f:
            w=csv.writer(f,delimiter='\t')
            w.writerow(['feature_index_zero_based','raw_column','variant_ID','chromosome','position','REF','ALT','gene_region','within_gene_boundaries'])
            for index,(r,name) in enumerate(zip(variants,expected)):
                w.writerow([index,name,r['ID'],r['#CHROM'],r['POS'],r['REF'],r['ALT'],'BRCA1' if r['#CHROM']=='17' else 'BRCA2',int(r['ID'] in gene_ids)])
        print(f'PREPARED: {dataset}: {nvariants:,} ALT-counting columns; {len(pilot_ids)} pilot variants')
        continue

    # Independent genotype representation check using exported diploid GTs.
    pilot={};vcf=Path(str(base)+'_pilot.vcf')
    with vcf.open() as f:
        for line in f:
            if line.startswith('#CHROM'):
                vcf_ids=line.rstrip().split('\t')[9:];break
        else:raise ValueError('Pilot VCF header absent')
        if vcf_ids!=ids:raise ValueError('Pilot VCF sample order mismatch')
        vbyid={r['ID']:r for r in variants}
        for line in f:
            if line.startswith('#') or not line.strip():continue
            fields=line.rstrip().split('\t');vid=fields[2]
            if vid not in pilot_ids or vid in pilot:raise ValueError('Unexpected/duplicated pilot variant')
            r=vbyid[vid]
            if (fields[0].removeprefix('chr'),fields[1],fields[3],fields[4])!=(r['#CHROM'],r['POS'],r['REF'],r['ALT']):raise ValueError('Pilot allele mismatch')
            if len(fields)!=9+2503:raise ValueError('Pilot VCF column count')
            gt_index=fields[8].split(':').index('GT')
            counts=[]
            for sample in fields[9:]:
                gt=re.split(r'[|/]',sample.split(':')[gt_index])
                if len(gt)!=2:raise ValueError('Expected diploid genotype')
                if '.' in gt:counts.append(None)
                else:
                    if not set(gt)<={'0','1'}:raise ValueError('Non-biallelic GT')
                    counts.append(sum(int(a) for a in gt))
            pilot[vid]=counts
    if set(pilot)!=set(pilot_ids):raise ValueError('Pilot variants missing')
    sums=[0]*nvariants;observed=[0]*nvariants;missing=0
    pilot_indices=[(i,r['ID']) for i,r in enumerate(variants) if r['ID'] in pilot]
    raw=Path(str(base)+'.raw')
    with raw.open() as f:
        header=f.readline().split()
        if [h.lstrip('#') for h in header[:6]]!=['FID','IID','PAT','MAT','SEX','PHENOTYPE']:raise ValueError('Unexpected export metadata columns')
        if header[6:]!=expected:raise ValueError('Export columns do not explicitly count expected ALT alleles')
        nrows=0
        for line in f:
            if not line.strip():continue
            values=line.split()
            if len(values)!=6+nvariants:raise ValueError('Raw matrix column count')
            if nrows>=2503 or values[1]!=ids[nrows] or values[0]!=split_by_id[values[1]]['FID']:raise ValueError('Raw sample identity/order mismatch')
            calls=[]
            for j,value in enumerate(values[6:]):
                if value=='NA':calls.append(None);missing+=1;continue
                number=float(value)
                if number not in (0,1,2):raise ValueError('Expected 0/1/2 hard-call ALT count')
                call=int(number);calls.append(call);sums[j]+=call;observed[j]+=2
            for index,vid in pilot_indices:
                if calls[index]!=pilot[vid][nrows]:raise ValueError(f'Raw/VCF dosage disagreement: {values[1]} {vid}')
            nrows+=1
    if nrows!=2503:raise ValueError('Raw matrix row count')
    # All-column totals checked against a separate PLINK allele-count report.
    acount=read(Path(str(base)+'_counts.acount'),'#CHROM')
    counts_by_id={r['ID']:r for r in acount}
    if len(acount)!=nvariants or set(counts_by_id)!={r['ID'] for r in variants}:raise ValueError('Allele-count inventory mismatch')
    for j,r in enumerate(variants):
        count=counts_by_id[r['ID']]
        if count['REF']!=r['REF'] or count['ALT']!=r['ALT']:raise ValueError('Count allele mismatch')
        if float(count['ALT_CTS'])!=sums[j] or int(count['OBS_CT'])!=observed[j]:raise ValueError('Raw totals disagree with PLINK ALT allele counts')
    for file in [raw,vcf,Path(str(base)+'_counts.acount'),Path(str(base)+'.features.tsv')]:sources[str(file)]=sha(file)
    summary.append([dataset,2503,nvariants,missing,len(pilot_ids),len(pilot_ids)*2503,2002,501])
    print(f'PASS: {dataset}: 2,503 samples; {nvariants:,} features; {missing:,} missing calls')
    print(f'PASS: all column totals agree with PLINK ALT counts; {len(pilot_ids)*2503:,} pilot genotypes agree with VCF GTs')

if args.stage=='verify':
    with (out/'genotype_export_summary.tsv').open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['dataset','samples','candidate_features','missing_genotype_calls','pilot_variants','pilot_genotypes_checked','training_samples','test_samples']);w.writerows(summary)
    (out/'genotype_export_provenance.json').write_text(json.dumps({'source_SHA256':sources,'coding':'0/1/2 ALT allele counts from hard-call genotypes; NA retained as missing. First six RAW metadata columns are not model features.','status':'Export only: no learned preprocessing, feature filtering, model fitting or test evaluation.'},indent=2))
    print('\nGENOTYPE EXPORT CHECKS PASSED.')
    print('Original unpruned inventories used; PCA-pruned markers do not define ML inputs.')
    print('Missing values preserved; family-aware assignments unchanged.')
    print('No model fitted or test performance examined.')
    print(f'Saved: {out}')
