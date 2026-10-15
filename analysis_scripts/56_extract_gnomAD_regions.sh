#!/usr/bin/env bash
set -euo pipefail
cd /mnt/c/BRCA_October26
mkdir -p reference/gnomAD_genomes_v4.1/indexes analysis/annotation/gnomAD metadata logs
exec > >(tee logs/56_extract_gnomAD_regions.log) 2>&1

# Check that the remote objects still match the metadata recorded in step 55.
python3 - <<'PY'
from pathlib import Path
from urllib.request import Request,urlopen
import json
p=Path('/mnt/c/BRCA_October26')
for r in json.loads((p/'metadata/gnomAD_genomes_v4.1_sources.json').read_text()):
    with urlopen(Request(r['url'],method='HEAD'),timeout=90) as response:
        now={k.lower():v for k,v in response.headers.items()}
    old={k.lower():v for k,v in r['VCF_headers'].items()}
    for k in ('content-length','etag','x-goog-generation'):
        if k in old and now.get(k)!=old[k]:raise RuntimeError(f'Remote source changed: chromosome {r["chromosome"]}, {k}')
print('PASS: remote source metadata unchanged since step 55.')
PY

REF=$(cat metadata/VEP116_fresh_reference_path.txt)
test -s "$REF" || { echo 'ERROR: reference FASTA is missing.'; exit 1; }
printf 'gene\tchromosome\textraction_start\textraction_end\tboundary_buffer_bp\n' \
    > metadata/gnomAD_regional_extraction.tsv
for CHR in 13 17; do
    if [ "$CHR" = 13 ]; then
        GENE=BRCA2; START=31305077; END=33410268
    else
        GENE=BRCA1; START=42034295; END=44180327
    fi
    URL="https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/gnomad.genomes.v4.1.sites.chr${CHR}.vcf.bgz"
    INDEX="/mnt/c/BRCA_October26/reference/gnomAD_genomes_v4.1/indexes/chr${CHR}.tbi"
    wget --tries=5 --timeout=90 -O "$INDEX" "${URL}.tbi"
    OUT="analysis/annotation/gnomAD/chr${CHR}"
    echo "=== Extracting ${GENE} region plus 10 kb boundary buffer ==="
    bcftools view --no-version --regions-overlap 0 \
        -r "chr${CHR}:${START}-${END}" -Oz \
        -o "${OUT}_source.vcf.gz" "${URL}##idx##${INDEX}"
    gzip -t "${OUT}_source.vcf.gz"
    printf '%s\t%s\t%s\t%s\t10000\n' "$GENE" "$CHR" "$START" "$END" \
        >> metadata/gnomAD_regional_extraction.tsv
done

python3 - <<'PY'
from pathlib import Path
from collections import Counter
import gzip,csv
p=Path('/mnt/c/BRCA_October26');out=p/'analysis/annotation/gnomAD';summary=[]
for chrom in ('13','17'):
    counts=Counter();filters=Counter()
    with gzip.open(out/f'chr{chrom}_source.vcf.gz','rt') as src,(out/f'chr{chrom}_smallvariants.vcf').open('w') as dst:
        for line in src:
            if line.startswith('#'):dst.write(line);continue
            fields=line.rstrip().split('\t');counts['source']+=1;filters[fields[6]]+=1
            ref,alt=fields[3:5]
            if ',' in alt:raise RuntimeError('Multiallelic record encountered: stop before splitting allele-specific INFO.')
            if not ref or not alt or not set(ref+alt)<=set('ACGT'):
                counts['non_sequence']+=1;continue
            if abs(len(ref)-len(alt))>=50:
                counts['outside_small_variant_definition']+=1;continue
            counts['retained']+=1;dst.write(line)
    assert counts['retained']>0,'No small variants retained'
    assert counts['source']==sum(counts[k] for k in ['retained','non_sequence','outside_small_variant_definition'])
    summary.append([chrom,counts['source'],counts['retained'],counts['non_sequence'],counts['outside_small_variant_definition']])
    print(f'Chromosome {chrom}: {dict(counts)}; source FILTER counts: {dict(filters)}')
with (out/'gnomAD_preparation_counts.tsv').open('w',newline='') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['chromosome','source_records','retained_small_variants','non_sequence_records','outside_small_variant_definition']);w.writerows(summary)
PY

for CHR in 13 17; do
    OUT="analysis/annotation/gnomAD/chr${CHR}"
    echo "=== Reference normalisation: chromosome ${CHR} ==="
    bcftools norm -f "$REF" -c e --old-rec-tag GNOMAD_ORIG -Ou \
        "${OUT}_smallvariants.vcf" \
        | bcftools sort -Oz -o "${OUT}_smallvariants_normalised.vcf.gz"
    gzip -t "${OUT}_smallvariants_normalised.vcf.gz"
    bcftools index -f -t "${OUT}_smallvariants_normalised.vcf.gz"
    echo "Normalised records: $(bcftools index -n "${OUT}_smallvariants_normalised.vcf.gz")"
done

sha256sum analysis/annotation/gnomAD/chr*_source.vcf.gz \
    analysis/annotation/gnomAD/chr*_smallvariants_normalised.vcf.gz \
    reference/gnomAD_genomes_v4.1/indexes/chr*.tbi \
    > metadata/gnomAD_regional_files.sha256
echo 'REGIONAL EXTRACTION AND NORMALISATION COMPLETE.'
echo 'All source FILTER labels retained; no PASS-only filtering performed.'
echo 'Extraction uses gene plus 1 Mb flanks, with an additional 10 kb buffer at each boundary.'
echo 'The buffer accommodates nearby representation shifts; unmatched variants will not be declared absent from gnomAD.'
echo 'Local file integrity and fingerprints checked; no full-chromosome checksum verification claimed.'
echo 'Allele matching and frequency summaries remain pending.'
