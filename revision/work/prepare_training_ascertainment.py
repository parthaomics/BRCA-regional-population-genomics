"""Export fixed-coordinate pre-MAF regional genotypes for ascertainment checks.

No --maf or --geno filter is applied here. --execute runs PLINK in Ubuntu;
without it, only input checks and the sample keep file are prepared.
Training-partition filtering and modelling are later stages.
"""
import argparse
import csv
import json
from pathlib import Path
import subprocess
from brca_matched_markers import rows, sha, require, write_tsv, put_json

REGIONS={'BRCA1':('17',42044295,44170327,43044295,43170327),
         'BRCA2':('13',31315077,33400268,32315077,32400268)}


def run(command, log):
    result=subprocess.run(command,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    log.write_text(result.stdout)
    if result.returncode:
        print(result.stdout,flush=True)
        raise RuntimeError('PLINK failed; see '+str(log))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--project',required=True,type=Path)
    ap.add_argument('--analysis',required=True,type=Path)
    ap.add_argument('--execute',action='store_true')
    args=ap.parse_args()
    project,base=args.project.resolve(),args.analysis.resolve()
    require(project!=base and project not in base.parents,'Keep new files outside original project')
    out=base/'training_ascertainment';out.mkdir(exist_ok=True)
    original=json.loads((base/'protocol.json').read_text())
    split_path=project/'metadata/ML/splits/sample_split_assignments.tsv'
    require(sha(split_path)==original['sources']['metadata/ML/splits/sample_split_assignments.tsv'],'Split changed')
    assignments=rows(split_path)
    lookup={r['IID']:r for r in assignments}
    require(len(lookup)==len(assignments)==2503 and 'NA20318' not in lookup and 'NA20317' in lookup,'Cohort')
    require(sum(r['PARTITION']=='train' for r in assignments)==2002 and sum(r['PARTITION']=='test' for r in assignments)==501,'Partition counts')
    require({r['FAMILY_GROUP'] for r in assignments if r['PARTITION']=='train'}.isdisjoint(
        {r['FAMILY_GROUP'] for r in assignments if r['PARTITION']=='test'}),'Family leakage')
    write_tsv(out/'cohort_keep.tsv',[{'#FID':r['FID'],'IID':r['IID']} for r in assignments])
    sources={}
    for locus,(chrom,*_) in REGIONS.items():
        for suffix in ['.pgen','.pvar','.psam']:
            p=project/f'qc/chr{chrom}_raw{suffix}'
            require(p.exists(),'Pre-MAF source missing: '+str(p))
            sources[p.relative_to(project).as_posix()]=dict(bytes=p.stat().st_size)
        log=project/f'qc/chr{chrom}_raw.log'
        sources[log.relative_to(project).as_posix()]=dict(sha256=sha(log))
    policy=dict(script_sha256=sha(Path(__file__)),helper_sha256=sha(Path(__file__).with_name('brca_matched_markers.py')),
        split_sha256=sha(split_path),cohort_keep_sha256=sha(out/'cohort_keep.tsv'),source_inventory=sources,
        coordinates={k:dict(chromosome=v[0],extended_start=v[1],extended_end=v[2],gene_start=v[3],gene_end=v[4]) for k,v in REGIONS.items()},
        extraction='Fixed 1-based inclusive intervals and fixed 2503-person cohort. Start qc/chr13_raw and chr17_raw BEFORE --geno and --maf filters. No learned filters applied during extraction.',
        allele_coding='Explicit ALT export-allele file built from regional PVAR. Verify raw header identities; preserve missing values for later fitting-only handling.',
        limitation='These raw files already reflect upstream biological variant-type selection/normalisation and cohort definition. This step removes reliance on full-cohort MAF and variant-missingness filtering; it does not recreate primary sequencing QC.',
        stage='Regional extraction only. Do not describe as completed training-only ascertainment until fitting-partition MAF/missingness and evaluation are implemented.')
    p=out/'extraction_policy.json'
    if p.exists():require(json.loads(p.read_text())==policy,'Extraction policy differs')
    else:put_json(p,policy)
    print('PASS: original pre-MAF source files present; fixed 2503-person cohort and pedigree split verified.',flush=True)
    if not args.execute:
        print('PREPARATION COMPLETE. No regional exports, filtering or model fitting executed.',flush=True);return
    version=subprocess.check_output(['plink2','--version'],text=True).strip()
    require('v2.0.0-a.6.9' in version,'Unexpected PLINK version')
    reports=[]
    for locus,(chrom,start,end,gstart,gend) in REGIONS.items():
        prefix=out/f'{locus}_preMAF'
        marker=out/f'{locus}_export_complete.json'
        if marker.exists():
            saved=json.loads(marker.read_text())
            require(saved['policy_sha256']==sha(p),'Export checkpoint policy changed')
            for name,digest in saved['outputs_sha256'].items():require(sha(out/name)==digest,'Export checkpoint changed')
            for name,digest in saved['sources_sha256'].items():require(sha(project/name)==digest,'Pre-MAF source changed')
            reports.append(saved['summary']);print('RESUME:',locus,flush=True);continue
        print('EXTRACTING PRE-MAF REGION:',locus,flush=True)
        raw=project/f'qc/chr{chrom}_raw'
        run(['plink2','--pfile',str(raw),'--keep',str(out/'cohort_keep.tsv'),'--chr',chrom,
             '--from-bp',str(start),'--to-bp',str(end),'--make-pgen','--threads','4','--memory','8000',
             '--out',str(prefix)],out/f'{locus}_extraction_console.txt')
        variants=[]
        with prefix.with_suffix('.pvar').open() as f:
            header=None
            for line in f:
                if line.startswith('##'):continue
                if line.startswith('#'):
                    header=line.strip().lstrip('#').split();continue
                require(header is not None,'Missing PVAR header')
                r=dict(zip(header,line.split()))
                require(str(r['CHROM']).removeprefix('chr')==chrom and start<=int(r['POS'])<=end,'Regional coordinates')
                require(',' not in r['ALT'],'Expected biallelic records')
                variants.append(dict(variant_ID=r['ID'],chromosome=chrom,position=int(r['POS']),REF=r['REF'],ALT=r['ALT'],
                    gene_region=locus,within_gene_boundaries=int(gstart<=int(r['POS'])<=gend)))
        require(len(variants)==len({r['variant_ID'] for r in variants}),'Duplicate IDs')
        alleles=out/f'{locus}_ALT_export_alleles.txt'
        alleles.write_text(''.join(r['variant_ID']+'\t'+r['ALT']+'\n' for r in variants))
        export=out/f'{locus}_preMAF_ALT'
        run(['plink2','--pfile',str(prefix),'--export','A','--export-allele',str(alleles),'--threads','4','--memory','8000',
             '--out',str(export)],out/f'{locus}_export_console.txt')
        rawfile=export.with_suffix('.raw')
        with rawfile.open() as f:
            require(next(f).split()[6:]==[r['variant_ID']+'_'+r['ALT'] for r in variants],'ALT export header mismatch')
            seen=set()
            for line in f:
                fid,iid,_=line.split(None,2)
                require(iid in lookup and iid not in seen and fid==lookup[iid]['FID'],'Exported sample identities')
                seen.add(iid)
            require(seen==set(lookup),'Exported cohort coverage')
        write_tsv(out/f'{locus}_features.tsv',variants)
        old=rows(project/'analysis/ML/genotypes/combined_flank1Mb_ALT.features.tsv')
        old_ids={r['variant_ID'] for r in old if r['gene_region']==locus}
        require(old_ids<={r['variant_ID'] for r in variants},'Original MAF inventory not contained in raw extraction')
        summary=dict(locus=locus,samples=2503,preMAF_extended_variants=len(variants),
            preMAF_gene_variants=sum(r['within_gene_boundaries'] for r in variants),original_extended_variants=len(old_ids))
        files=[prefix.with_suffix(s) for s in ['.pgen','.pvar','.psam']]+[rawfile,alleles,out/f'{locus}_features.tsv']
        saved=dict(policy_sha256=sha(p),summary=summary,
            outputs_sha256={f.name:sha(f) for f in files},
            sources_sha256={f.relative_to(project).as_posix():sha(f) for f in [raw.with_suffix(s) for s in ['.pgen','.pvar','.psam']]})
        put_json(marker,saved);reports.append(summary)
    put_json(out/'EXTRACTION_COMPLETE.json',dict(status='Pre-MAF regional extraction complete; training-only filtering not yet applied',
        policy_sha256=sha(p),plink_version=version,regions=reports))
    print(json.dumps(reports,indent=2),flush=True)
    print('PRE-MAF EXTRACTION COMPLETE. No MAF/missingness thresholds applied and no models fitted.',flush=True)


if __name__=='__main__':main()
