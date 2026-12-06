"""Prepare or execute training-only PLINK LD pruning before count matching.

Default: verify inputs and write commands only. --execute: run the three PLINK
commands in Ubuntu, audit retained IDs and report feasible matched quotas.
No classifier fits or test outcomes are used by this script.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import shlex
import subprocess


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(8388608), b''):
            h.update(block)
    return h.hexdigest()


def read(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write(path, records):
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', required=True, type=Path)
    parser.add_argument('--analysis', required=True, type=Path)
    parser.add_argument('--execute', action='store_true')
    parser.add_argument('--plink2', default='plink2')
    args = parser.parse_args()
    project, analysis = args.project.resolve(), args.analysis.resolve()
    require(project != analysis and project not in analysis.parents, 'Outputs must be outside original project')
    out = analysis / 'ld_control'
    out.mkdir(exist_ok=True)
    original = json.loads((analysis / 'protocol.json').read_text())
    for name, digest in original['sources'].items():
        require(sha(project / name.replace('\\', '/')) == digest, 'Input changed: '+name)
    split = read(project / 'metadata/ML/splits/sample_split_assignments.tsv')
    train = [r for r in split if r['PARTITION'] == 'train']
    test = [r for r in split if r['PARTITION'] == 'test']
    require(len(train) == 2002 and len(test) == 501 and len({r['IID'] for r in split}) == 2503,
            'Participant counts/identities')
    require({r['FAMILY_GROUP'] for r in train}.isdisjoint({r['FAMILY_GROUP'] for r in test}), 'Family leakage')
    require({r['IID'] for r in train}.isdisjoint({r['IID'] for r in test}), 'Participant leakage')
    write(out / 'training_keep.tsv', [{'#FID': r['FID'], 'IID': r['IID']} for r in train])
    features = read(project / 'analysis/ML/genotypes/combined_flank1Mb_ALT.features.tsv')
    require(len(features) == len({r['variant_ID'] for r in features}) == 20943, 'Variant IDs')
    # PLINK's LD code uses founders. Confirm that all training records in this
    # genotype file are represented as founders, so none are silently dropped.
    psam = read(project / 'analysis/PCA/combined_flank1Mb.psam')
    psam_by_id = {r['IID']: r for r in psam}
    for r in train:
        record = psam_by_id[r['IID']]
        for column in ['PAT', 'MAT']:
            require(record.get(column, '0') in ['0', '', 'NA', '-9'],
                    'Nonfounder in input: founder handling must be resolved explicitly')
    subsets = {
        'gene': [r for r in features if r['within_gene_boundaries'] == '1'],
        'extended': features,
        'flank_only': [r for r in features if r['within_gene_boundaries'] == '0']}
    require([len(subsets[k]) for k in ['gene', 'extended', 'flank_only']] == [877, 20943, 20066],
            'Inventory sizes')
    policy = dict(script_sha256=sha(Path(__file__)), original_protocol_sha256=sha(analysis/'protocol.json'),
        training_samples=2002, test_samples_used=0, input_inventory='Original full-cohort-filtered fixed inventory',
        window_kb=500, step_variants=1, r_squared_threshold=0.2, indep_order=2,
        method='PLINK unphased hard-call genotype LD pruning separately for gene, extended and flank-only pools, across the two chromosomes; training samples only.',
        quota_rule='Common fraction s=min(1, retained_count[inventory,locus]/original_gene_count[locus]) over all three inventories and both loci. Quotas floor(579*s), floor(298*s); identical quotas across inventories. No outcome-based choice.',
        sampling='After pruning, 30 uniform without-replacement panel draws in every inventory at common locus quotas; gene panels may also require sampling.',
        limitations=['Pooled training LD pruning controls correlations within 500 kb; it does not guarantee ancestry-specific independence or remove longer-range correlations.',
                     'MAF distributions can differ; pruning preferentially retains variants according to PLINK rules.',
                     'This is a fixed-inventory sensitivity analysis; full-cohort initial variant ascertainment remains.',
                     'Pruning across development samples is for fixed held-out classification. A future fold-based ranking analysis needs a separately specified eligible universe and leakage policy.'],
        training_keep_sha256=sha(out/'training_keep.tsv'))
    policy_path = out/'policy.json'
    if policy_path.exists():
        require(json.loads(policy_path.read_text()) == policy, 'LD protocol differs; do not reuse output')
    else:
        policy_path.write_text(json.dumps(policy, indent=2)+'\n')
    commands = []
    for kind, records in subsets.items():
        extract = out / (kind+'_eligible.txt')
        extract.write_text(''.join(r['variant_ID']+'\n' for r in records))
        command = [args.plink2, '--pfile', str(project/'analysis/PCA/combined_flank1Mb'),
                   '--keep', str(out/'training_keep.tsv'), '--extract', str(extract),
                   '--indep-pairwise', '500kb', '1', '0.2', '--indep-order', '2',
                   '--threads', '4', '--memory', '8000', '--out', str(out/kind)]
        commands.append((kind, command))
    # This file is explanatory; --execute uses structured arguments, not a shell.
    (out/'planned_commands.txt').write_text('\n'.join(shlex.join(c) for _, c in commands)+'\n')
    print('PASS: genotype hashes and disjoint participant/family assignments verified.', flush=True)
    print('Training-only keep list: 2002 participants; 501 test participants excluded.', flush=True)
    if not args.execute:
        print('PREPARATION COMPLETE: no LD commands executed and no models fitted.', flush=True)
        return
    version = subprocess.check_output([args.plink2, '--version'], text=True).strip()
    require('v2.0.0-a.6.9' in version, 'Expected original PLINK2 v2.0.0-a.6.9; found '+version)
    print(version, flush=True)
    for kind, command in commands:
        print('PRUNING:', kind, flush=True)
        completed = subprocess.run(command, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        (out/(kind+'_console.txt')).write_text(completed.stdout)
        if completed.returncode:
            print(completed.stdout, flush=True)
            raise RuntimeError('PLINK failed for '+kind)
    counts, retained_records = [], []
    for kind, records in subsets.items():
        eligible = {r['variant_ID']: r for r in records}
        retained = (out/(kind+'.prune.in')).read_text().split()
        removed = (out/(kind+'.prune.out')).read_text().split()
        require(len(retained) == len(set(retained)) and len(removed) == len(set(removed)), 'Duplicate pruning IDs')
        require(set(retained).isdisjoint(removed) and set(retained)|set(removed) == set(eligible),
                'Pruned ID lists do not partition the inventory')
        log = (out/(kind+'.log')).read_text()
        require('2002 samples' in log, 'Confirm sample count in PLINK log')
        for locus in ['BRCA1', 'BRCA2']:
            kept = [v for v in retained if eligible[v]['gene_region'] == locus]
            counts.append(dict(inventory=kind, locus=locus,
                eligible=sum(r['gene_region'] == locus for r in records), retained=len(kept)))
        retained_records.extend(dict(inventory=kind, variant_ID=v, locus=eligible[v]['gene_region']) for v in retained)
    scale = min([1.] + [r['retained']/({'BRCA1':579, 'BRCA2':298}[r['locus']]) for r in counts])
    quotas = {'BRCA1': math.floor(579*scale), 'BRCA2': math.floor(298*scale)}
    require(min(quotas.values()) > 0, 'Insufficient variants for a two-locus comparison')
    for r in counts:
        require(quotas[r['locus']] <= r['retained'], 'Quota exceeds availability')
    write(out/'retained_counts.tsv', counts)
    write(out/'retained_variants.tsv', retained_records)
    report = dict(status='LD pruning complete; no classifier fits', counts=counts, matched_quotas=quotas,
        matched_total=sum(quotas.values()), plink_version=version, policy_sha256=sha(policy_path),
        outputs_sha256={name:sha(out/name) for name in ['retained_counts.tsv','retained_variants.tsv']})
    (out/'LD_COMPLETE.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report, indent=2), flush=True)
    print('LD CONTROL COMPLETE. Matching counts is now feasible; classification and ranking analyses are not yet run.', flush=True)


if __name__ == '__main__':
    main()
