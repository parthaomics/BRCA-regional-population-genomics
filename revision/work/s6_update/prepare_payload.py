"""Read-only source extraction and typed payload for the six S6 additions."""
from collections import defaultdict
import csv,hashlib,json,shutil
from pathlib import Path

HOME=Path(__file__).resolve().parents[2]
OUT=HOME/'outputs/S6_Update_2026_12_05'
OUT.mkdir(exist_ok=True)
SOURCE=Path(r'C:\BRCA_November2026\BMJCCGC\Sup_Fig_Tables\Supplementary_Table_S6.xlsx')
BASE=HOME/'outputs/Matched_Markers_2026_12_03_v2/repeated_controlled'
MODEL=BASE/'models_and_rankings';VERIFY=MODEL/'verification';DIST=MODEL/'maf_ld_distributions'
SOURCES={}


def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def read(p):
    with p.open(newline='') as f:r=list(csv.DictReader(f,delimiter='\t'))
    SOURCES[str(p.relative_to(BASE)).replace('\\','/')]=dict(sha256=digest(p),records=len(r))
    return r


def load(p):
    SOURCES[str(p.relative_to(BASE)).replace('\\','/')]=dict(sha256=digest(p))
    return json.loads(p.read_text())


def section(title,data,columns,note=''):
    """columns: (source key, readable header, text/int/float, width)."""
    result=[]
    for record in data:
        row=[]
        for key,label,kind,width in columns:
            value=record.get(key)
            if value in ['',None]:row.append(None)
            elif kind=='text':row.append(str(value))
            elif kind=='int':
                number=float(value);assert number.is_integer(),(key,value)
                row.append(int(number))
            else:row.append(float(value))
        result.append(row)
    assert result,title
    return dict(title=title,note=note,headers=[c[1] for c in columns],kinds=[c[2] for c in columns],
                widths=[c[3] for c in columns],rows=result)


def c(key,label=None,kind='float',width=19.33):return(key,label or key,kind,width)
R=c('regime','Predictor setting','text',25)
I=c('inventory','Inventory','text',22)
M=c('model','Model','text',20)
MET=c('metric','Metric','text',24)
REP=c('repeat','Allocation','int',16)
SCOPE=c('scope','Locus','text',20)
LEVEL=c('level','Ranking unit','text',20)
CUT=c('cutoff','Ranking cutoff','text',22)
STAT=c('metric','Stability measure','text',25)

backup=OUT/'Supplementary_Table_S6_original_backup.xlsx'
if backup.exists():assert digest(backup)==digest(SOURCE),'Source changed after backup'
else:shutil.copyfile(SOURCE,backup)
run=load(MODEL/'REPEATED_CONTROLS_COMPLETE.json')
assert run['panels']==450 and run['fit_references']==3150
for name,value in run['outputs'].items():assert digest(MODEL/name)==value
validation=load(VERIFY/'VERIFICATION.json')
for name,value in validation['outputs_sha256'].items():assert digest(VERIFY/name)==value
dist_complete=load(DIST/'COMPLETE.json')
for name,value in dist_complete['outputs_sha256'].items():assert digest(DIST/name)==value
ready=load(BASE/'PREPARATION_COMPLETE.json')
model_policy=load(MODEL/'policy.json')
prep_policy=load(BASE/'preparation_policy.json')
environment=load(MODEL/'environment.json')

design=[
 dict(item='Reference worksheets',description='Existing PCA, classification, original sample assignments, SHAP stability and representative-variant worksheets retain the original reference analysis. The six added worksheets report the separate repeated controlled analysis.'),
 dict(item='Cohort and reserved explanation families',description='The source cohort contains 2,503 participants. All 137 members of 100 documented families were reserved globally. The same 100 explanation participants, 20 per super-population, were used for every ranking fit. The remaining 2,366 participants formed the controlled fitting and test allocations.'),
 dict(item='Controlled allocations',description='Ten new population-stratified whole-family allocations, approximately 80% training and 20% test, with five whole-family inner folds. Controlled test sets contain 472–474 participants. They differ from the original 501-person test set and earlier full-cohort allocation sensitivities.'),
 dict(item='Inventory definitions',description='gene: variants within BRCA1 or BRCA2 gene boundaries. extended: each gene plus 1 Mb on either side. flank_only: the extended inventory excluding every gene-boundary variant. Coordinates follow Supplementary Table S1.'),
 dict(item='Predictor-setting codes',description='unpruned_large: 801 predictors, 529 BRCA1 and 272 BRCA2. unpruned_small: 58 predictors, 38 BRCA1 and 20 BRCA2. LD_small: 58 LD-pruned predictors at the same locus quotas. Counts are identical across inventories and controlled allocations.'),
 dict(item='Repeated panel sampling',description='Five panels per inventory, setting and allocation were sampled without replacement within each locus, using frozen random seeds before test evaluation. There are 450 panels. Panels can overlap and must not be treated as independent participant replications.'),
 dict(item='Training-only eligibility',description='Pre-MAF candidates were filtered at called-genotype MAF ≥1% and variant missingness ≤5% within each outer training partition and each of its five inner fitting partitions. The common candidate universe is the intersection of these six eligibility sets. Test and explanation participants do not determine eligibility.'),
 dict(item='LD pruning before count matching',description='PLINK2 pruning used a 500-kb window, a one-variant step, unphased genotype r² threshold 0.2 and indep-order 2, separately by inventory in every inner fitting partition. The common LD pool is the intersection of five retained lists. Global quotas were chosen from the available training-derived counts.'),
 dict(item='Frozen classification settings',description='Outer-training classifiers use multinomial logistic regression with C=0.1 and XGBoost with depth 3, 250 trees and learning rate 0.05. Other settings follow the original selected models. Parameters were frozen, not retuned within the repeated analysis.'),
 dict(item='Preprocessing',description='Mean imputation, constant-feature removal and logistic-regression scaling are learned within fitting partitions. No explanation or test participant enters model fitting. Documented family groups stay intact; this does not establish genetic unrelatedness.'),
 dict(item='Classification and ranking fits',description='There are 900 outer classifier fits and 2,250 inner XGBoost refits, giving 3,150 fits. Held-out classification and five-fold ranking reproducibility are separate outcomes. The same fixed explanation panel is used for all ranking refits.'),
 dict(item='TreeSHAP and grouped importance',description='Exact native XGBoost contributions use raw class margins. Bias is excluded. Global importance averages absolute contributions across the 100 explanation participants and five classes. LD-group importance sums signed contributions over included group members before taking the mean absolute value. Training-cover references vary between fitted models.'),
 dict(item='Reference LD groups',description='Within each allocation, connected components link common eligible variants with pooled outer-training unphased r² ≥0.8 within 1 Mb. Test and explanation participants are excluded. Components can chain variants and do not establish independent causal or regulatory signals.'),
 dict(item='Ranking cutoffs and universes',description='Top-5, top-10, top-20 and top-50 positive-importance features or groups, plus floor(10% of the eligible universe), with a minimum of one. Cutoffs require k smaller than the universe. Zero-importance features are not added to fill lists. Top-50 selects most of a 58-variant panel.'),
 dict(item='Stability statistics',description='Mean pairwise Jaccard overlap and Nogueira chance-adjusted stability are calculated within each fixed panel. Nogueira values may be negative. Candidate or LD-group identities are not compared across disjoint panels or different allocations. Five fitting folds overlap.'),
 dict(item='Uncertainty and variation',description='Within each allocation, 10,000 family-group bootstrap resamples are stratified by super-population and shared across all panels and models. The five marker panels are held fixed. Across-allocation SDs and ranges are descriptive, not independent-replication confidence intervals. Within-panel-draw variation is reported separately.'),
 dict(item='Distribution summaries',description='MAF uses called diploid genotypes in the outer training set. LD is squared ALT-hardcall Pearson correlation, pairwise complete if needed, without imputation. Only same-locus pairs are included. Primary LD summaries use distances 0–500 kb, including zero-distance allele-defined records; distance-band and all-pair summaries are supplied.'),
 dict(item='Distribution aggregation',description='First average five panel summaries within each allocation, then summarise allocation means. Quantiles are averages of panel quantiles, not quantiles of pooled repeated observations. Histogram bins are left-inclusive and right-exclusive except the last bin, which includes its upper bound. ECDF values include observations at or below the grid value.'),
 dict(item='Remaining differences',description='Count matching and LD pruning do not match MAF or physical spacing. Pruning changes retained marker composition and the MAF spectrum. Pooled LD is not ancestry-specific and the pruning window does not remove all longer-range correlations. Changes cannot be attributed solely to LD.'),
 dict(item='Missing results',description='Blank estimates indicate an undefined or unsupported result, not zero. Ranking summaries require all five panel estimates to be defined within an allocation. LD-group cutoff availability can vary with the number of represented groups. Defined-panel and allocation counts accompany the relevant results.'),
 dict(item='Recorded software',description='Controlled model packages: '+', '.join(k+' '+v for k,v in environment['packages'].items())+'. LD pruning used PLINK2 v2.0.0-a.6.9 (29 January 2025). Descriptive validation and distribution summaries record NumPy '+dist_complete['numpy_version']+'.'),
]
regimes=[dict(setting='unpruned_large',brca1=529,brca2=272,total=801,pruning='None'),
 dict(setting='unpruned_small',brca1=38,brca2=20,total=58,pruning='None'),
 dict(setting='LD_small',brca1=38,brca2=20,total=58,pruning='500 kb; r² 0.2')]
plan=read(MODEL/'panel_variants.tsv');panel_groups=defaultdict(list)
for r in plan:panel_groups[r['panel_id']].append(r)
panels=[]
for pid,rs in panel_groups.items():
 first=rs[0]
 panels.append(dict(panel_id=pid,repeat=first['repeat'],regime=first['regime'],inventory=first['inventory'],draw=first['draw'],
     BRCA1=sum(r['locus']=='BRCA1' for r in rs),BRCA2=sum(r['locus']=='BRCA2' for r in rs),features=len(rs)))
splitcounts=read(BASE/'split_counts.tsv');inventorycounts=read(BASE/'common_inventory_counts.tsv')
allfits=read(MODEL/'full_fit_metrics.tsv');outer=[r for r in allfits if r['partition']=='outer']
assert len(outer)==900
classification=read(VERIFY/'classification_summary.tsv');repeated=read(VERIFY/'classification_repeat_means.tsv')
panelspread=read(VERIFY/'marker_panel_spread.tsv')
contrasts=read(VERIFY/'classification_difference_summary.tsv');CIs=read(VERIFY/'classification_paired_CIs.tsv')
rank=read(VERIFY/'ranking_summary.tsv');rankdiff=read(VERIFY/'ranking_difference_summary.tsv')
rankrepeat=read(VERIFY/'ranking_repeat_means.tsv');rankpanel=read(MODEL/'full_stability.tsv')
mafs=read(DIST/'MAF_distribution_summary.tsv');mafh=read(DIST/'MAF_histogram_summary.tsv')
mafr=read(DIST/'per_allocation_MAF_distribution_summary.tsv');mafp=read(DIST/'panel_MAF_summary.tsv')
lds=read(DIST/'LD_distribution_summary.tsv');ldh=read(DIST/'LD_histogram_summary.tsv')
ldr=read(DIST/'per_allocation_LD_distribution_summary.tsv')
ldp=[r for r in read(DIST/'panel_LD_summary.tsv') if r['window'] in ['within_500kb','all_same_locus']]
ecdf=read(DIST/'ECDF_summary.tsv');diagnostics=read(DIST/'inner_fitting_LD_diagnostics.tsv')

sheets=[]
sheets.append(dict(name='Panel design',note='Repeated controlled analysis. The original reference results remain in the existing worksheets. Source identifiers and fingerprints are listed below.',sections=[
 section('Design and interpretation',design,[c('item','Item','text',34),c('description','Description','text',156.25)]),
 section('Matched predictor counts',regimes,[c('setting','Predictor setting','text',32.5),c('brca1','BRCA1 variants','int'),c('brca2','BRCA2 variants','int'),c('total','Combined variants','int'),c('pruning','LD pruning','text',30)]),
 section('Allocation and population counts',splitcounts,[REP,c('population','Super-population','text',22),c('partition','Partition','text',20),c('participants','Participants','int'),c('family_groups','Family groups','int')]),
 section('Training-derived candidate counts',inventorycounts,[REP,I,c('locus','Locus','text',20),c('common_unpruned','Common unpruned variants','int',26),c('common_LD','Common LD-pruned variants','int',28)]),
 section('Sampled panels',panels,[c('panel_id','Panel identifier','text',42),REP,R,I,c('draw','Panel draw','int',16),c('BRCA1','BRCA1 variants','int'),c('BRCA2','BRCA2 variants','int'),c('features','Combined variants','int')]),
 ]))
sheets.append(dict(name='Classification',note='Scores are proportions. Five panel scores are averaged within each allocation before summarising ten allocations. Allocation SD and panel-draw SD are distinct and are not confidence intervals.',sections=[
 section('Classification across allocations',classification,[R,I,M,MET,c('repeats','Allocations','int'),c('mean','Mean score'),c('SD','Allocation SD'),c('minimum','Minimum allocation mean',width=26),c('maximum','Maximum allocation mean',width=26)]),
 section('Allocation means',repeated,[REP,R,I,M,MET,c('mean','Mean score'),c('panels','Panel draws','int')]),
 section('Variation among panel draws',panelspread,[REP,R,I,M,MET,c('SD','Panel-draw SD'),c('minimum','Minimum panel score',width=24),c('maximum','Maximum panel score',width=24)]),
 section('Individual outer classifier results',outer,[REP,R,I,c('draw','Panel draw','int',16),M,c('fitting_samples','Training participants','int',24),c('evaluation_samples','Test participants','int',22),c('candidate_features','Candidate predictors','int',24),c('retained_features','Retained predictors','int',24),c('accuracy','Accuracy'),c('macro_F1','Macro F1')])]))
sheets.append(dict(name='Paired contrasts',note='Direction: extended or flank-only minus gene-boundary performance. Differences are proportions. Allocation-specific 95% intervals use 10,000 shared family-bootstrap resamples; across-allocation SD/ranges are descriptive.',sections=[
 section('Paired differences across allocations',contrasts,[R,I,M,MET,c('repeats','Allocations','int'),c('mean','Mean paired difference',width=25),c('SD','Allocation SD'),c('minimum','Minimum paired difference',width=28),c('maximum','Maximum paired difference',width=28),c('repeats_positive','Positive allocations','int',23),c('repeats_negative','Negative allocations','int',23)]),
 section('Allocation-specific paired confidence intervals',CIs,[REP,R,I,M,MET,c('difference','Paired difference'),c('CI95_lower','CI95 lower'),c('CI95_upper','CI95 upper')])]))
sheets.append(dict(name='Ranking stability',note='Descriptive stability across five overlapping inner fits on a fixed explanation panel. Candidate/group universes are panel-specific. Blank estimates are undefined or unsupported; actual selection sizes and defined counts are reported.',sections=[
 section('Ranking stability across allocations',rank,[R,I,LEVEL,CUT,STAT,c('repeats','Defined allocations','int',24),c('mean','Mean stability'),c('SD','Allocation SD'),c('minimum','Minimum allocation mean',width=27),c('maximum','Maximum allocation mean',width=27)]),
 section('Paired stability contrasts across allocations',rankdiff,[R,I,LEVEL,CUT,STAT,c('repeats','Defined allocations','int',24),c('mean','Mean difference vs gene',width=26),c('SD','Allocation SD'),c('minimum','Minimum difference'),c('maximum','Maximum difference'),c('repeats_positive','Positive allocations','int',24),c('repeats_negative','Negative allocations','int',24)]),
 section('Allocation-level ranking estimates',rankrepeat,[REP,R,I,LEVEL,CUT,STAT,c('mean','Mean stability'),c('eligible_panels','Eligible panels','int'),c('defined_panels','Defined panels','int')]),
 section('Panel-level stability and selection sizes',rankpanel,[c('panel_id','Panel identifier','text',42),REP,R,I,c('draw','Panel draw','int',16),LEVEL,CUT,c('top_k','Nominal selected count','int',26),c('eligible_universe','Eligible universe','int',22),c('mean_Jaccard','Mean Jaccard'),c('Nogueira_stability','Nogueira stability',width=24),c('selected_min','Minimum actual selected','int',28),c('selected_max','Maximum actual selected','int',28),c('recurring_all_five','Recurring in all five fits','int',28),c('selected_any_fold','Selected in any fit','int',25)])]))
mfcols=[R,I,SCOPE,c('allocations','Allocations','int'),c('mean_mean','Mean MAF'),c('mean_allocation_SD','SD of allocation mean',width=25),c('q05_mean','Mean 5th percentile',width=23),c('q25_mean','Mean 25th percentile',width=24),c('median_mean','Mean panel median',width=23),c('q75_mean','Mean 75th percentile',width=24),c('q95_mean','Mean 95th percentile',width=24),c('mean_missing_fraction_mean','Mean missing fraction',width=26)]
histcols=[R,I,SCOPE,c('lower','Bin lower'),c('upper','Bin upper'),c('allocations','Allocations','int'),c('proportion_mean','Mean proportion',width=22),c('proportion_allocation_SD','Allocation SD'),c('proportion_defined_allocations','Defined allocations','int',25)]
curvecols=[R,I,SCOPE,c('grid','Evaluation value',width=22),c('allocations','Allocations','int'),c('proportion_mean','Mean cumulative proportion',width=30),c('proportion_allocation_SD','Allocation SD'),c('proportion_defined_allocations','Defined allocations','int',25)]
sheets.append(dict(name='MAF distributions',note='Outer-training MAF only. Quantiles are averages of panel quantiles, not pooled-observation quantiles. Histogram bins include the lower bound; only the final bin includes its upper bound. ECDF values include the evaluation value.',sections=[
 section('MAF distribution across allocations',mafs,mfcols),
 section('MAF histogram proportions',mafh,histcols),
 section('MAF summaries within allocation',mafr,[REP,R,I,SCOPE,c('panels','Panel draws','int'),c('mean','Mean MAF'),c('q05','Mean 5th percentile',width=23),c('q25','Mean 25th percentile',width=24),c('median','Mean panel median',width=23),c('q75','Mean 75th percentile',width=24),c('q95','Mean 95th percentile',width=24),c('mean_missing_fraction','Mean missing fraction',width=26)]),
 section('Panel-level MAF summaries',mafp,[c('panel_id','Panel identifier','text',42),REP,R,I,c('draw','Panel draw','int',16),SCOPE,c('variants','Variants','int'),c('mean','Mean MAF'),c('minimum','Minimum MAF'),c('q25','25th percentile'),c('median','Median MAF'),c('q75','75th percentile'),c('maximum','Maximum MAF'),c('mean_missing_fraction','Mean missing fraction',width=26)]),
 section('MAF cumulative distributions',[r for r in ecdf if r['measure']=='MAF'],curvecols)]))
window=c('window','Distance window','text',28)
ldcols=[R,I,SCOPE,window,c('allocations','Allocations','int'),c('mean_mean','Mean r²'),c('mean_allocation_SD','SD of allocation mean',width=25),c('q05_mean','Mean 5th percentile',width=23),c('q25_mean','Mean 25th percentile',width=24),c('median_mean','Mean panel median',width=23),c('q75_mean','Mean 75th percentile',width=24),c('q95_mean','Mean 95th percentile',width=24),c('n_valid_mean','Mean defined pairs',width=23),c('undefined_pairs_mean','Mean undefined pairs',width=25),c('fraction_r2_ge_0_2_mean','Mean fraction r² ≥0.2',width=27),c('fraction_r2_ge_0_8_mean','Mean fraction r² ≥0.8',width=27)]
sheets.append(dict(name='LD distributions',note='Outer-training genotype r² for same-locus pairs only; cross-chromosome pairs excluded. Primary window: 0–500 kb inclusive. Distance bands after the first are lower-exclusive/upper-inclusive. Undefined pairs are excluded and counted. Count matching does not match spacing or MAF.',sections=[
 section('LD distributions across allocations',lds,ldcols),
 section('LD histogram proportions',ldh,[R,I,SCOPE,window]+histcols[3:]),
 section('LD summaries within allocation',ldr,[REP,R,I,SCOPE,window,c('panels','Panel draws','int'),c('mean','Mean r²'),c('median','Mean panel median',width=23),c('n_valid','Mean defined pairs',width=23),c('undefined_pairs','Mean undefined pairs',width=25),c('fraction_r2_ge_0_2','Mean fraction r² ≥0.2',width=27),c('fraction_r2_ge_0_8','Mean fraction r² ≥0.8',width=27),c('mean_defined_panels','Defined panels for mean','int',28)]),
 section('Panel-level LD for primary and full windows',ldp,[c('panel_id','Panel identifier','text',42),REP,R,I,c('draw','Panel draw','int',16),SCOPE,window,c('pairs_considered','Pairs considered','int',23),c('n_valid','Defined pairs','int',20),c('undefined_pairs','Undefined pairs','int',22),c('zero_distance_pairs','Zero-distance pairs','int',26),c('mean','Mean r²'),c('median','Median r²'),c('q95','95th percentile'),c('maximum','Maximum r²'),c('fraction_r2_ge_0_2','Fraction r² ≥0.2',width=23),c('fraction_r2_ge_0_8','Fraction r² ≥0.8',width=23)]),
 section('LD cumulative distributions within 500 kb',[r for r in ecdf if r['measure']=='LD_r2'],curvecols),
 section('LD-pruning diagnostics in fitting partitions',diagnostics,[c('panel_id','Panel identifier','text',42),REP,R,I,c('draw','Panel draw','int',16),c('locus','Locus','text',20),c('fold','Inner fold','int',16),c('fitting_samples','Fitting participants','int',24),c('pairs','Pairs within 500 kb','int',25),c('maximum_r2','Maximum r²'),c('pairs_above_0_2_tolerance','Pairs above 0.2 + tolerance','int',32)])]))

validation_rows=[dict(check='Panel MAF comparisons with saved training statistics',count=dist_complete['MAF_reference_checks'],result='All matched'),
 dict(check='PLINK high-LD pair comparisons',count=dist_complete['PLINK_pairs_checked'],result='Maximum absolute difference <0.0000005'),
 dict(check='Locus-by-panel-by-fold pruning diagnostics',count=dist_complete['inner_pruning_diagnostic_rows'],result='No within-500-kb pairs above 0.2 + 0.00002')]
sheets[0]['sections'].append(section('Distribution verification',validation_rows,[c('check','Check','text',74),c('count','Comparisons','int',22),c('result','Result','text',100)]))
catalog=[dict(source=name,records=info.get('records'),sha256=info['sha256']) for name,info in sorted(SOURCES.items())]
sheets[0]['sections'].append(section('Analysis-source catalogue',catalog,[c('source','Analysis archive file','text',100),c('records','Records','int',22),c('sha256','SHA256','text',90)]))
sheets[0]['sections'][0]['layout']='wide_description'
sheets[0]['sections'][-2]['layout']='wide_result'
sheets[0]['sections'][-1]['layout']='wide_result'
definitions=[
 ('Reference scope','The pre-existing result worksheets and rows 8–16 of these definitions describe the original reference analysis. The six added worksheets describe the separate controlled analysis and do not replace the original values.'),
 ('New controlled worksheets','Panel design, Classification, Paired contrasts, Ranking stability, MAF distributions and LD distributions contain the final repeated controlled analysis. Source-file identifiers and SHA256 fingerprints are recorded in Panel design.'),
 ('Controlled cohort and explanation panel','Exclude all 137 members of 100 fixed explanation families globally. The same 100 individuals, 20 per super-population, are used only for explaining models. The remaining 2,366 participants enter ten new outer allocations; test sizes are 472–474, not the original 501.'),
 ('Matched predictor counts','unpruned_large: 529 BRCA1 + 272 BRCA2 = 801. unpruned_small and LD_small: 38 + 20 = 58. Five random panels per inventory and setting in each of ten controlled allocations; 450 panels in total. Sampling is independent of test performance.'),
 ('Controlled eligibility and LD','Eligibility uses MAF ≥1% and variant missingness ≤5% within outer training and each inner fitting partition, with common eligible candidates across all six partitions. LD pruning is repeated within inner fitting folds before count matching: 500 kb, step 1, unphased r² 0.2, indep-order 2.'),
 ('Controlled models and preprocessing','Original selected parameters are frozen without retuning. Mean imputation and constant removal are fitted within each fitting partition, with fitting-only scaling for logistic regression. The controlled extension includes 900 outer classifiers and 2,250 inner XGBoost ranking fits.'),
 ('Fixed-panel SHAP stability','The same explanation participants are used in all refits. Top-5/10/20/50 and proportional top-10% lists include positive-importance entries only. Actual selected sizes are reported. Nogueira correction is descriptive; overlapping folds do not support independent-fold tests. Training-cover references still vary.'),
 ('Controlled LD groups','Allocation-specific connected components link pooled outer-training pairs with unphased r² ≥0.8 within 1 Mb. Test and explanation participants are excluded. Sum signed contributions of represented group members before averaging absolute values. Components are not independent causal signals.'),
 ('Controlled uncertainty','10,000 stratified family-group bootstrap resamples per allocation, seed 20261260 + allocation number. Identical weights across all panels/models. Panel draws fixed during resampling. Compute five-panel means within allocation before cross-allocation summaries. Across-allocation SD/ranges are not confidence intervals.'),
 ('MAF and LD reporting','Outer-training MAF quantiles, histograms and ECDFs are reported for combined and individual loci. LD uses pairwise-complete ALT-hardcall squared correlation without imputation, excludes cross-chromosome pairs and reports undefined pairs separately. Primary distance is 0–500 kb; other bands and all same-locus pairs are supplied.'),
 ('Distribution averaging and blanks','Quantiles are means of panel quantiles. Average five panel distributions within allocation before averaging ten allocation means. Blank estimates are unavailable or infeasible, not zero. Defined counts identify partial coverage. The panel inventories are not MAF-matched.'),
 ('Controlled interpretation','These are within-cohort, fixed-setting sensitivity analyses, not external validation or fully nested tuning. Pruning changes marker composition and MAF as well as LD. Raw Jaccard values across different candidate counts and cutoffs require caution. Full source details are in the Panel design catalogue.'),
 ('Controlled software records','Model package versions are listed in Panel design. Models use the recorded Ubuntu environment. Bootstrap and descriptive distribution validation record their own NumPy version in the source manifests and do not alter fitted models.'),
]
payload=dict(source_path=str(SOURCE),source_sha256=digest(SOURCE),sheets=sheets,definitions_additions=definitions,
 definitions_B7='Supporting population-structure, reference classification and variant-presentation results, together with repeated controlled comparisons of predictor counts, LD, classification and ranking reproducibility. Original reference worksheets are retained; source datasets and full contribution archives are separate.',
 style=dict(font='Arial',body_size=11,title_size=12,title_row_height=30,header_row_height=58,body_row_height=23.15,table_style='TableStyleLight1'),
 source_files=SOURCES)
(OUT/'payload.json').write_text(json.dumps(payload,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print('Prepared six typed worksheets:',[(s['name'],sum(len(t['rows']) for t in s['sections'])) for s in sheets])
print('Original backup retained; no Excel workbook authored by this extraction script.')
