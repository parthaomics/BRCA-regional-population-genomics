#!/usr/bin/env bash
set -euo pipefail
cd /mnt/c/BRCA_October26
mkdir -p reference/gnomAD_genomes_v4.1/headers metadata logs
exec > >(tee logs/55_check_gnomAD_sources.log) 2>&1
command -v bcftools >/dev/null || { echo 'ERROR: bcftools is required.'; exit 1; }

python3 - <<'PY'
from pathlib import Path
from urllib.request import Request,urlopen
from datetime import datetime,timezone
import json
p=Path('/mnt/c/BRCA_October26');records=[]
for chrom in ('13','17'):
    url=f'https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/gnomad.genomes.v4.1.sites.chr{chrom}.vcf.bgz'
    with urlopen(Request(url,method='HEAD'),timeout=90) as response:
        headers=dict(response.headers.items())
    h={k.lower():v for k,v in headers.items()}
    with urlopen(Request(url,headers={'Range':'bytes=0-0'}),timeout=90) as response:
        if response.status!=206:raise RuntimeError('Source does not support partial requests; stop before reading data.')
        response.read(1)
    # Verify that the associated index is available without downloading it yet.
    with urlopen(Request(url+'.tbi',method='HEAD'),timeout=90) as response:
        index_headers=dict(response.headers.items())
    records.append({'chromosome':chrom,'release':'4.1','dataset':'genomes','url':url,'index_url':url+'.tbi','checked_UTC':datetime.now(timezone.utc).isoformat(),'VCF_headers':headers,'index_headers':index_headers})
    print(f'Chromosome {chrom}: source and index accessible; byte-range requests supported; full chromosome size {int(h["content-length"])/1e9:.2f} GB.')
(p/'metadata/gnomAD_genomes_v4.1_sources.json').write_text(json.dumps(records,indent=2))
PY

for CHR in 13 17; do
    URL="https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/gnomad.genomes.v4.1.sites.chr${CHR}.vcf.bgz"
    echo "=== Reading chromosome ${CHR} header ==="
    bcftools view --no-version -h "$URL" \
        > "reference/gnomAD_genomes_v4.1/headers/chr${CHR}.header.txt"
done

python3 - <<'PY'
from pathlib import Path
import re,hashlib
p=Path('/mnt/c/BRCA_October26');fingerprints=[]
for chrom,length in [('13',114364328),('17',83257441)]:
    path=p/f'reference/gnomAD_genomes_v4.1/headers/chr{chrom}.header.txt';text=path.read_text()
    assert text.startswith('##fileformat=VCF'), 'Not a VCF header'
    contig=re.search(rf'^##contig=<ID=chr{chrom},length=(\d+)(?:,|>)',text,re.M)
    assert contig and int(contig.group(1))==length,'Unexpected contig or assembly length'
    fields=set(re.findall(r'^##INFO=<ID=([^,]+),',text,re.M))
    assert {'AC','AN','AF'}.issubset(fields),'Expected global allele-frequency fields are missing'
    relevant=[f for f in ['AF','AC','AN','AF_afr','AN_afr','AF_amr','AN_amr','AF_eas','AN_eas','AF_nfe','AN_nfe','AF_sas','AN_sas'] if f in fields]
    print(f'PASS: chromosome {chrom} length matches GRCh38; INFO fields: '+', '.join(relevant))
    for line in text.splitlines():
        if line.startswith(('##reference=','##gnomAD','##source=','##fileDate=')): print(line[:300])
    fingerprints.append(f'{hashlib.sha256(path.read_bytes()).hexdigest()}  {path}\n')
(p/'metadata/gnomAD_genomes_v4.1_headers.sha256').write_text(''.join(fingerprints))
print('SOURCE AND HEADER CHECKS PASSED.')
print('Pinned release: gnomAD v4.1 genomes. Source metadata and header fingerprints saved.')
print('Full chromosome VCFs have not been downloaded; regional extraction and allele matching remain pending.')
print('Header checks and local fingerprints are not full-file checksum verification.')
PY
