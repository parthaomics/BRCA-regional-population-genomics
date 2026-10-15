"""Compare selected supplied XLSX tables with the packaged analysis records.

Requires openpyxl. This does not claim that every cell in all workbooks has been
validated: the checked worksheets and row counts are printed explicitly.
"""
import argparse
import csv
import math
from pathlib import Path
import re
from openpyxl import load_workbook

ROOT=Path(__file__).resolve().parents[1]

def read(path):
    with path.open(newline='',encoding='utf-8-sig') as f:
        return list(csv.DictReader(f,delimiter='\t'))

def norm(value):return re.sub('[^a-z0-9]','',str(value).lower())

def equal(a,b):
    if a in (None,'') and b in (None,''):return True
    if isinstance(a,str) and isinstance(b,str):return a==b
    try:return math.isclose(float(a),float(b),rel_tol=1e-10,abs_tol=1e-10)
    except (ValueError,TypeError):return str(a)==str(b)

def sheet_rows(sheet,first):
    it=iter(sheet.values)
    for row in it:
        if row and norm(row[0])==norm(first):
            headers=list(row);break
    else:raise ValueError(f'Header not found in {sheet.title}')
    return [dict(zip(headers,row)) for row in it if row and row[0] is not None]

def compare(workbook,sheet,first,source,keys):
    supplied=sheet_rows(workbook[sheet],first)
    expected=read(ROOT/'reference_results'/source)
    canonical=lambda r:{norm(k):v for k,v in r.items() if k is not None}
    a=[canonical(r) for r in supplied];b=[canonical(r) for r in expected]
    key=lambda r:tuple(str(r[norm(k)]) for k in keys)
    lookup={key(r):r for r in b}
    if len(a)!=len(b) or len(lookup)!=len(b):raise ValueError(f'Row count: {sheet}')
    seen=set()
    for row in a:
        k=key(row)
        if k in seen or k not in lookup:raise ValueError(f'Row identity: {sheet} {k}')
        seen.add(k)
        for col,value in row.items():
            if col not in lookup[k]:raise ValueError(f'Unmapped column: {sheet} {col}')
            if not equal(value,lookup[k][col]):raise ValueError(f'Cell differs: {sheet} {k} {col}')
    print(f'PASS: {sheet}: {len(a)} rows; all supplied columns reconciled')

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--supplementary-dir',required=True,type=Path)
    args=parser.parse_args()
    w=load_workbook(args.supplementary_dir/'Supplementary_Table_S1.xlsx',read_only=True,data_only=True)
    names={'Gene boundaries':'gene','Gene + 1 Mb flanks':'flank1Mb',
           'Gene + 500 kb flanks (sensitivity)':'flank500kb'}
    regions={(r['gene'],r['dataset']):r for r in read(ROOT/'reference_results/tables/BRCA_region_dataset_counts.tsv')}
    supplied=sheet_rows(w['S1A Genomic intervals'],'Gene')
    supplied=[r for r in supplied if r['Gene'] in ('BRCA1','BRCA2')]
    if len(supplied)!=6:raise ValueError('S1A row count')
    for r in supplied:
        s=regions[r['Gene'],names[r['Dataset']]]
        interval=f"chr{s['chromosome']}:{int(s['start']):,}\u2013{int(s['end']):,}"
        if r['GRCh38 interval']!=interval or not equal(r['Samples'],s['samples']) or not equal(r['Variants'],s['variants']):
            raise ValueError('S1A interval or count mismatch')
    populations={r['population']:int(r['samples']) for r in read(ROOT/'reference_results/tables/primary_population_counts.tsv') if r['group_type']=='population'}
    supplied=sheet_rows(w['S1B Population composition'],'Super-population')
    supplied=[r for r in supplied if r['Population'] in populations]
    if len(supplied)!=26:raise ValueError('S1B population count')
    for r in supplied:
        if not equal(r['Individuals'],populations[r['Population']]):raise ValueError('S1B participant count')
    sensitivity=read(ROOT/'reference_results/tables/HWE_FST_sensitivity_summary.tsv')
    supplied=sheet_rows(w['S1C FST sensitivity'],'Gene')
    supplied=[r for r in supplied if r['Gene'] in ('BRCA1','BRCA2')]
    if len(supplied)!=6:raise ValueError('S1C row count')
    for r in supplied:
        s=[x for x in sensitivity if x['gene']==r['Gene'] and x['dataset']==names[r['Interval']]]
        for resolution,number in [('5superpop','5'),('26pop','26')]:
            source=next(x for x in s if x['resolution']==resolution)
            for target,key in [(f'Primary mean FST ({number})','primary_mean_pairwise_FST'),
                               (f'HWE-excluded mean FST ({number})','HWE_excluded_mean_pairwise_FST')]:
                if not equal(r[target],source[key]):raise ValueError('S1C FST mismatch')
        if not equal(r['Maximum absolute pairwise change'],max(float(x['maximum_absolute_pairwise_change']) for x in s)):
            raise ValueError('S1C maximum change')
    print('PASS: S1A intervals/counts, S1B population counts and S1C FST estimates')
    w.close()
    w=load_workbook(args.supplementary_dir/'Supplementary_Table_S3.xlsx',read_only=True,data_only=True)
    specifications=[
        ('LD decay','gene','tables/LD_decay_10kb.tsv',['gene','dataset','population','distance min bp']),
        ('LD pair counts','gene','tables/LD_report_summary.tsv',['gene','dataset','population']),
        ('Block sensitivity','gene','tables/gene_block_sensitivity_summary.tsv',['gene','population','analysis']),
        ('All block details','gene','tables/gene_block_details.tsv',['gene','population','analysis','block number']),
        ('Block definitions','gene','tables/haplotypes/block_definitions.tsv',['gene','block ID']),
        ('Marker order','gene','tables/haplotypes/block_marker_order.tsv',['gene','block ID','marker order']),
        ('All haplotypes','gene','tables/haplotypes/block_haplotype_frequencies.tsv',['gene','block ID','haplotype ID']),
        ('Phase checks','gene','tables/phased_gene_SNP_checks.tsv',['gene']),
    ]
    for spec in specifications:compare(w,*spec)
    w.close()
    w=load_workbook(args.supplementary_dir/'Supplementary_Table_S4.xlsx',read_only=True,data_only=True)
    # Display headers use spaces where analysis headers use underscores.
    compare(w,'Integrated inventory','gene region',
            'analysis/annotation/integrated/Integrated_variant_inventory.tsv',['variant ID'])
    w.close()
    w=load_workbook(args.supplementary_dir/'Supplementary_Table_S5.xlsx',read_only=True,data_only=True)
    specifications=[
        ('Heldout intervals','dataset','analysis/ML/heldout/bootstrap/heldout_metric_CIs.tsv',['dataset','model','metric']),
        ('CV configurations','dataset','analysis/ML/training_CV/CV_configuration_summary.tsv',['dataset','configuration']),
        ('CV fold scores','dataset','analysis/ML/training_CV/CV_fold_scores.tsv',['dataset','configuration','fold']),
        ('Population performance','dataset','analysis/ML/heldout/heldout_population_metrics.tsv',['dataset','model','population']),
        ('Confusion matrices','dataset','analysis/ML/heldout/heldout_confusion_matrices.tsv',['dataset','model','true population','predicted population']),
        ('Paired model differences','dataset','analysis/ML/heldout/bootstrap/paired_model_differences.tsv',['dataset','metric']),
        ('SHAP stability','dataset','analysis/ML/SHAP_stability/stability_model_summary.tsv',['dataset']),
        ('Fold overlaps','dataset','analysis/ML/SHAP_stability/fold_top50_overlap.tsv',['dataset','fold A','fold B']),
        ('Candidate evidence','dataset','analysis/ML/variant_presentation/complete_candidate_evidence.tsv',['dataset','variant ID']),
    ]
    for spec in specifications:compare(w,*spec)
    w.close()

if __name__=='__main__':main()
