#!/usr/bin/env bash
set -euo pipefail
cd /mnt/c/BRCA_October26
mkdir -p reference/GTEx_v8/downloads reference/GTEx_v8/tissues metadata logs
exec > >(tee logs/50_download_GTEx_v8.log) 2>&1

python3 - <<'PY'
from pathlib import Path
from urllib.request import Request,urlopen
from datetime import datetime,timezone
import json
p=Path('/mnt/c/BRCA_October26')
urls=[
 'https://storage.googleapis.com/adult-gtex/bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_eQTL.tar',
 'https://storage.googleapis.com/gtex_analysis_v8/single_tissue_qtl_data/GTEx_Analysis_v8_eQTL.tar']
path=p/'metadata/GTEx_v8_download.json'
saved=json.loads(path.read_text()) if path.exists() else None
if saved: urls=[saved['url']]
for url in urls:
    try:
        with urlopen(Request(url,method='HEAD'),timeout=90) as response:
            headers=dict(response.headers.items())
        h={k.lower():v for k,v in headers.items()}
        size=int(h['content-length'])
        md5=next((v.strip()[4:] for v in h.get('x-goog-hash','').split(',') if v.strip().startswith('md5=')),None)
        if not md5: raise RuntimeError('Source did not provide an MD5: stop before downloading.')
        record={'url':url,'bytes':size,'md5_base64':md5,'checked_UTC':datetime.now(timezone.utc).isoformat(),'headers':headers}
        if saved and any(saved[k]!=record[k] for k in ['url','bytes','md5_base64']):
            raise RuntimeError('Remote archive changed. Stop rather than resume a different object.')
        path.write_text(json.dumps(record,indent=2))
        (p/'metadata/GTEx_v8_download_url.txt').write_text(url+'\n')
        print('Source:',url);print('Archive size (GB):',round(size/1e9,2))
        break
    except Exception as error:
        print('Source check:',error)
else: raise SystemExit('ERROR: no verified download source available.')
PY

URL=$(cat metadata/GTEx_v8_download_url.txt)
ARCHIVE=reference/GTEx_v8/downloads/GTEx_Analysis_v8_eQTL.tar
wget --continue --tries=10 --timeout=90 --waitretry=10 \
    -O "$ARCHIVE" "$URL"

python3 - <<'PY'
from pathlib import Path,PurePosixPath
import base64,csv,gzip,hashlib,json,shutil,tarfile
p=Path('/mnt/c/BRCA_October26')
archive=p/'reference/GTEx_v8/downloads/GTEx_Analysis_v8_eQTL.tar'
source=json.loads((p/'metadata/GTEx_v8_download.json').read_text())
if archive.stat().st_size!=source['bytes']: raise SystemExit('ERROR: archive size mismatch.')
md5=hashlib.md5();sha=hashlib.sha256()
with archive.open('rb') as f:
    for block in iter(lambda:f.read(8*1024*1024),b''): md5.update(block);sha.update(block)
if base64.b64encode(md5.digest()).decode()!=source['md5_base64']:
    raise SystemExit('ERROR: archive MD5 differs from the source; no extraction performed.')
print('PASS: archive size and source MD5 match.')
(p/'metadata/GTEx_v8_archive.sha256').write_text(f'{sha.hexdigest()}  {archive}\n')
tissues=['Breast_Mammary_Tissue','Ovary','Prostate','Pancreas','Whole_Blood','Testis']
out=p/'reference/GTEx_v8/tissues'
with tarfile.open(archive,'r:') as tar:
    members=tar.getmembers()
    selected=[]
    for tissue in tissues:
        name=f'{tissue}.v8.signif_variant_gene_pairs.txt.gz'
        found=[m for m in members if m.isfile() and PurePosixPath(m.name).name==name]
        if len(found)!=1: raise SystemExit(f'ERROR: expected exactly one archive member for {name}; found {len(found)}')
        selected.append((found[0],out/name))
    for member,dest in selected:
        # Copy only the chosen file stream: never extract archive paths.
        with tar.extractfile(member) as src,dest.open('wb') as dst: shutil.copyfileobj(src,dst)
print('=== Validating six significant-association files ===')
fingerprints=[]
for tissue in tissues:
    path=out/f'{tissue}.v8.signif_variant_gene_pairs.txt.gz'
    rows=0
    with gzip.open(path,'rt') as f:
        reader=csv.DictReader(f,delimiter='\t')
        required={'variant_id','gene_id','pval_nominal','slope'}
        if not required.issubset(reader.fieldnames or []): raise SystemExit(f'ERROR: unexpected columns in {path.name}: {reader.fieldnames}')
        for row in reader:
            fields=row['variant_id'].split('_')
            if len(fields)!=5 or fields[-1]!='b38' or int(fields[1])<1:
                raise SystemExit(f'ERROR: unexpected variant identifier: {row["variant_id"]}')
            if not 0<=float(row['pval_nominal'])<=1: raise SystemExit('ERROR: invalid nominal P-value.')
            float(row['slope']);rows+=1
    if not rows: raise SystemExit(f'ERROR: empty association file: {tissue}')
    digest=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''): digest.update(block)
    fingerprints.append(f'{digest.hexdigest()}  {path}\n')
    print(f'PASS: {tissue}: {rows:,} records; gzip stream, required columns and b38 IDs checked.')
(p/'metadata/GTEx_v8_tissue_files.sha256').write_text(''.join(fingerprints))
print('GTEx v8 DOWNLOAD AND STRUCTURE CHECKS PASSED.')
print('Variant matching and Excel summaries have not yet been performed.')
PY
