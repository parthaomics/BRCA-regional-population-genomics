from pathlib import Path
import csv, json, hashlib, shutil, math
from collections import Counter
import numpy as np
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor, Color
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
import pypdfium2 as pdfium

P=Path('C:/BRCA_October26')
O=Path('outputs/BRCA_Sections_2_4_3_4'); O.mkdir(parents=True,exist_ok=True)
(O/'figures').mkdir(exist_ok=True)
sources={}
def read(rel):
    f=P/rel; sources[str(f)]=hashlib.sha256(f.read_bytes()).hexdigest()
    with f.open(newline='',encoding='utf-8-sig') as h:return list(csv.DictReader(h,delimiter='\t'))
def typed(x):
    if not isinstance(x,str):return x
    if x=='':return None
    try:
        if any(t in x for t in ('.','e','E')):return float(x)
        return int(x)
    except ValueError:return x
def spec(name,rows,note,headers=None):
    headers=headers or list(rows[0])
    return dict(name=name,headers=headers,rows=[[typed(r.get(h,'')) for h in headers] for r in rows],note=note)

metrics=read('analysis/ML/heldout/heldout_model_metrics.tsv')
ci=read('analysis/ML/heldout/bootstrap/heldout_metric_CIs.tsv')
paired=read('analysis/ML/heldout/bootstrap/paired_model_differences.tsv')
pop=read('analysis/ML/heldout/heldout_population_metrics.tsv')
conf=read('analysis/ML/heldout/heldout_confusion_matrices.tsv')
stable=read('analysis/ML/SHAP_stability/stability_model_summary.tsv')
main=read('analysis/ML/variant_presentation/main_variant_presentation.tsv')
candidates=read('analysis/ML/variant_presentation/complete_candidate_evidence.tsv')
splits=read('metadata/ML/splits/sample_split_assignments.tsv')
cv=read('analysis/ML/training_CV/CV_configuration_summary.tsv')
cvfold=read('analysis/ML/training_CV/CV_fold_scores.tsv')
overlap=read('analysis/ML/SHAP_stability/fold_top50_overlap.tsv')
pca_file=P/'analysis/PCA/report/workbook_data.json'
sources[str(pca_file)]=hashlib.sha256(pca_file.read_bytes()).hexdigest()
pca=json.loads(pca_file.read_text())
C={(r['dataset'],r['model'],r['metric']):r for r in ci}
M={(r['dataset'],r['model']):r for r in metrics}
assert len(metrics)==12 and len(ci)==48 and len(paired)==24 and len(main)==20 and len(candidates)==529
assert len(splits)==2503 and sum(r['PARTITION']=='test' for r in splits)==501
# Independently recompute all classification metrics from the saved 501 predictions.
groups=['AFR','AMR','EAS','EUR','SAS']
matrices={}
for r in metrics:
    ds,model=r['dataset'],r['model']; rows=read(f'analysis/ML/heldout/predictions/{ds}_{model}.tsv')
    assert len(rows)==501 and len({t['IID'] for t in rows})==501
    cm=np.zeros((5,5),int)
    for t in rows:cm[groups.index(t['true_superpopulation']),groups.index(t['predicted_superpopulation'])]+=1
    assert list(cm.sum(1))==[132,69,101,101,98]
    tp=cm.diagonal(); recall=tp/cm.sum(1); precision=np.divide(tp,cm.sum(0),where=cm.sum(0)!=0)
    f1=2*tp/(cm.sum(0)+cm.sum(1)); calc={'accuracy':tp.sum()/501,'balanced_accuracy':recall.mean(),'macro_F1':f1.mean(),'weighted_F1':np.average(f1,weights=cm.sum(1))}
    for k,v in calc.items():assert abs(v-float(r[k]))<1e-12 and abs(v-float(C[ds,model,k]['estimate']))<1e-12
    for i,g in enumerate(groups):
        pr=next(t for t in pop if t['dataset']==ds and t['model']==model and t['population']==g)
        assert abs(float(pr['precision'])-precision[i])<1e-12 and abs(float(pr['recall'])-recall[i])<1e-12
        for j,h in enumerate(groups):assert int(next(t['count'] for t in conf if t['dataset']==ds and t['model']==model and t['true_population']==g and t['predicted_population']==h))==cm[i,j]
    matrices[ds,model]=cm
# Independently check percentile intervals against stored bootstrap distributions.
bf=P/'analysis/ML/heldout/bootstrap/bootstrap_metric_distributions.npz';sources[str(bf)]=hashlib.sha256(bf.read_bytes()).hexdigest()
with np.load(bf) as b:
    names=['accuracy','balanced_accuracy','macro_F1','weighted_F1']
    for (ds,model),r in M.items():
        a=b[f'{ds}__{model}'];assert a.shape==(10000,4)
        for j,k in enumerate(names):
            q=np.quantile(a[:,j],[.025,.975]); assert np.allclose(q,[float(C[ds,model,k]['CI95_lower']),float(C[ds,model,k]['CI95_upper'])],rtol=0,atol=1e-12)
    for r in paired:
        j=names.index(r['metric']);d=b[f"{r['dataset']}__logistic"][:,j]-b[f"{r['dataset']}__xgboost"][:,j]
        assert np.allclose(np.quantile(d,[.025,.975]),[float(r['CI95_lower']),float(r['CI95_upper'])],rtol=0,atol=1e-12)

labels={'combined_gene':'Combined gene boundaries','BRCA1_gene':'BRCA1 gene','BRCA2_gene':'BRCA2 gene','combined_flank1Mb':'Combined genes + 1 Mb flanks','BRCA1_flank1Mb':'BRCA1 + 1 Mb flanks','BRCA2_flank1Mb':'BRCA2 + 1 Mb flanks'}
table4=[]
for ds in ('combined_gene','combined_flank1Mb'):
    for model in ('logistic','xgboost'):
        r=M[ds,model];a=C[ds,model,'accuracy'];f=C[ds,model,'macro_F1']
        table4.append({'Dataset':labels[ds],'Model':'Logistic regression' if model=='logistic' else 'XGBoost','Features':int(r['candidate_features']),'Accuracy':float(a['estimate']),'Accuracy CI lower':float(a['CI95_lower']),'Accuracy CI upper':float(a['CI95_upper']),'Macro F1':float(f['estimate']),'Macro F1 CI lower':float(f['CI95_lower']),'Macro F1 CI upper':float(f['CI95_upper'])})
main_specs=[spec('Table 4',table4,'Held-out classification of five super-populations, n=501. 95% percentile intervals use 10,000 stratified family-group bootstrap replicates and are conditional on the fixed fitted models and split.'),spec('Table 5',main,'Balanced representative list: five variants per gene and scope, ordered by training-fold top-50 recurrence then mean absolute SHAP. This is not a global top-20 ranking. Annotations provide context, not a clinical score.')]
support=[]
for n in (0,1,3):
    s=dict(pca[n]);s['name']={0:'PCA runs',1:'PCA comparisons',3:'PCA eigenvalues'}[n];s['note']='Descriptive regional PCA on all 2,503 participants. First ten eigenvalues do not give total variance explained.';support.append(s)
support += [spec('Sample assignments',splits,'Fixed pedigree-group assignments. Pedigree grouping does not establish genetic unrelatedness.'),spec('CV configurations',cv,'Training-only tuning CV. Fold mean scores are not independent final performance.'),spec('CV fold scores',cvfold,'Four configurations in six datasets, five family-aware folds: 120 fits.'),spec('Heldout intervals',ci,'All 12 frozen models; four metrics with 95% stratified family-group bootstrap percentile intervals. No models refitted.'),spec('Population performance',pop,'Precision, recall and F1 from the same 501 held-out participants.'),spec('Confusion matrices',conf,'Rows are true population; columns are predicted population. Counts are unnormalised.'),spec('Paired model differences',paired,'Logistic regression minus XGBoost, using shared bootstrap weights. Conditional paired intervals; no formal P values.'),spec('SHAP stability',stable,'Five overlapping training folds. Recurrence and Jaccard are descriptive post-selection stability measures.'),spec('Fold overlaps',overlap,'Top-50 overlap across ten fold pairs per model.'),spec('Candidate evidence',candidates,'All 529 model-variant candidates in at least one training-fold top-50 list. Repeated variants across models remain distinct records.')]
notes=[
{'Item':'Supplementary Dataset S5','Description':'Supporting population-structure, classification and training-derived variant-presentation results. Source genotype datasets and individual SHAP contribution archives are retained separately.'},
{'Item':'Participants and predictors','Description':'2,503 participants; 877 combined gene-boundary or 20,943 combined extended-region ALT dosage features. Six datasets include combined and separate-locus models.'},
{'Item':'Feature ascertainment','Description':'The pooled MAF >=0.01 inventory was defined using the complete cohort before ML splitting. Constant-feature removal and logistic scaling were fitted within fitting partitions. No missing calls required imputation.'},
{'Item':'Splitting','Description':'Custom super-population-stratified greedy allocation of pedigree groups; seeds 20261009 (holdout) and 20261010 (CV). Training=2002, test=501. This is not StratifiedGroupKFold.'},
{'Item':'Logistic regression','Description':'Multinomial logistic regression, L2 penalty, lbfgs, max_iter=3000, tol=1e-4; C in {0.1,1}. All selected C=0.1. StandardScaler fitted within fitting partitions.'},
{'Item':'XGBoost','Description':'multi:softprob, five classes, hist, learning_rate=0.05, subsample=1, colsample_bytree=1, reg_lambda=1, CPU, four threads, seed=20261009; depth/round combinations (2,150) and (3,250). All selected (3,250). No early stopping.'},
{'Item':'Model selection','Description':'Highest mean five-fold macro F1 within each dataset/model; exact ties retain first listed configuration. Final settings frozen before held-out evaluation. No test-based retuning.'},
{'Item':'Uncertainty','Description':'10,000 bootstrap replicates, seed=20261011. Resample family groups with replacement within each true super-population, retaining all group members. Same weights for all models. 95% percentile intervals, linear quantiles.'},
{'Item':'TreeSHAP','Description':'Native XGBoost exact pred_contribs=True, approx_contribs=False, strict_shape=True. Raw-class-margin scale; training tree-cover reference. Bias excluded from mean absolute SHAP, averaged across individuals and all five classes. SHAP package TreeExplainer was not used.'},
{'Item':'Stability and presentation','Description':'Refit frozen XGBoost settings in the five original training folds; explain only each validation fold. Main list: five variants per gene within boundaries and five per gene outside boundaries from the respective combined models. Recurrence then mean fold SHAP determines order; annotations do not select variants.'},
{'Item':'Interpretation','Description':'Population-label classification and descriptive tag-variant prioritisation, not disease-risk prediction, genetic unrelatedness, causality or external replication. No enrichment or permutation tests were performed.'},
{'Item':'Software','Description':'PLINK2 2.0.0-a.6.9 (29 Jan 2025); Python 3.14; numpy 2.5.3; scikit-learn 1.9.1; XGBoost 3.4.1. Version-locked environment retained in metadata/ML.'},
{'Item':'Source provenance','Description':'Project TSV/JSON/NPZ files are recorded with SHA256 fingerprints in source_manifest.json beside this delivery. The source analysis and model outputs are preserved.'}]
support.append(spec('Definitions and methods',notes,'Definitions apply throughout Supplementary Dataset S5.'))
(O/'main_workbook_data.json').write_text(json.dumps(main_specs,allow_nan=False))
(O/'supp_workbook_data.json').write_text(json.dumps(support,allow_nan=False))

def interval(ds,model,k,percent=False):
    r=C[ds,model,k];scale=100 if percent else 1;digits=2 if percent else 4
    return f"{float(r['estimate'])*scale:.{digits}f} (95% CI {float(r['CI95_lower'])*scale:.{digits}f}–{float(r['CI95_upper'])*scale:.{digits}f})"
unique=len({r['variant_ID'] for r in candidates})
main_counts=Counter(r['VEP_highest_impact'] for r in main)
ccre=sum(r['cCRE_classes']!='No primary overlap' for r in main)
gtex=sum(r['GTEx_target_context']!='No matched significant association' for r in main)
clin=sum(r['ClinVar_CLNSIG']!='No exact match' for r in main)

methods='''2.4 Population structure, machine learning and variant prioritisation

Population structure was examined using BRCA1 and BRCA2 variants separately and in combined datasets. Combined gene-boundary and gene-plus-1-Mb datasets contained 877 and 20,943 variants, respectively, in 2,503 participants. Extended intervals comprised the complete gene boundaries plus 1 Mb on each side. PLINK2 v2.0.0-a.6.9 was used for LD pruning and exact calculation of ten principal components [29,30]. Initial combined analyses used 50-variant windows, five-variant steps and an r² threshold of 0.2 (--indep-pairwise 50 5 0.2). Sensitivity analyses used 500-kb windows, one-variant steps and the same r² threshold (--indep-pairwise 500kb 1 0.2), including separate-locus analyses. The first two PCs were plotted using the supplied five super-population labels. Concordance between centred PCA subspaces was assessed descriptively using principal angles and their mean squared cosines. PCA used the complete cohort and was not used to define ML predictors. Percentages of total variance explained were not calculated because only ten eigenvalues were exported.

Individual-level additive ALT-allele dosages (0, 1 or 2) were exported from the unpruned datasets. Six predictor sets represented BRCA1, BRCA2 and their combination for gene boundaries and extended regions. Variant identities and ALT dosage totals were verified against PLINK allele counts, with an independent VCF genotype check. All genotype calls were complete. The pooled MAF ≥0.01 inventory had been defined in the full 2,503-participant cohort before ML splitting; the evaluation therefore concerns this fixed common-variant inventory. Super-population labels (AFR, AMR, EAS, EUR and SAS) were the classification outcome, with no disease phenotype used.

Conservative pedigree groups were formed using documented family identifiers and relationship links, including links through relatives outside the selected cohort. A custom allocation stratified by super-population assigned intact groups to a fixed training set and held-out test set. Within each super-population, groups were allocated in descending size to the currently smallest of five bins, randomising equal-size order and ties. The predefined first bin was reserved for testing; five validation folds were then constructed within the training set using the same allocation approach. Seeds were 20261009 for the holdout and 20261010 for training folds. No pedigree group crossed a fitting/validation or training/test boundary. This precaution does not establish genetic unrelatedness.

Multinomial L2-regularised logistic regression was implemented using scikit-learn v1.9.1 [35], alongside XGBoost v3.4.1 multiclass gradient boosting (multi:softprob) [21]. Constant predictors were removed within each fitting partition; logistic-regression standardisation was also fitted within that partition. Logistic models used the lbfgs solver, a maximum of 3,000 iterations and C values of 0.1 or 1. XGBoost configurations paired tree depths of 2 and 3 with 150 and 250 boosting rounds, respectively. Fixed settings included learning rate 0.05, subsample and column-sampling fractions of 1, L2 regularisation of 1, histogram tree construction, four CPU threads and seed 20261009. No early stopping was used. For each dataset and model family, the configuration with the highest mean five-fold macro F1 was selected; exact ties retained the first listed configuration. Tuning CV scores were treated as model-selection estimates rather than independent final performance. Selected settings were frozen before fitting on all training participants and evaluating the held-out set.

Performance was assessed using accuracy, balanced accuracy, macro and weighted F1, population-specific precision and recall, and confusion matrices. Ninety-five per cent percentile confidence intervals were computed using 10,000 family-group bootstrap replicates stratified by true super-population (seed 20261011). Groups were sampled with replacement within each stratum, retaining all members of each sampled group. Shared replicate weights were used for paired model differences. Models were not refitted during bootstrapping; intervals are conditional on the fixed training set, fitted models and holdout split. No formal P values were calculated.

Frozen XGBoost models were interpreted using native exact TreeSHAP contributions [23,41], with pred_contribs=True and approx_contribs=False. Contributions explained raw class margins using the training tree-cover reference, rather than predicted probabilities. Contributions plus the bias term were checked against raw margins, and softmax-transformed margins were checked against saved probabilities. Global importance excluded the bias term and averaged absolute contributions across all explained individuals and five classes. All 501 held-out participants were explained for each final model. Training-derived stability was assessed separately by refitting each selected XGBoost configuration in the original five training folds and explaining only the corresponding validation participants. Top-50 recurrence and pairwise Jaccard overlap were summarised descriptively. These overlapping folds and previously selected settings do not constitute independent validation of ranking stability.

A balanced list of 20 representative variants was prepared from the combined-model training-fold rankings. Five variants per gene were selected within gene boundaries from the combined gene-boundary model, and five per gene outside the boundaries from the combined extended-region model. Eligible variants appeared in at least one training-fold top-50 list. Within each stratum, ordering used top-50 recurrence, then mean fold mean absolute SHAP, with variant identifiers resolving ties. The quotas served presentation and did not define a statistical or clinical threshold; the list is not a global top-20 ranking. Exact variant-identity joins added five-super-population ALT frequencies, phased SNP-block marker membership and the annotations described in Section 2.3. Annotations were contextual evidence and did not enter selection or a composite score. All model-specific training candidates were retained in Supplementary Dataset S5. Correlated variants were interpreted as potentially interchangeable population-informative tags, without inferring independent causal effects or disease association. No annotation-enrichment tests were performed.
'''
cg=next(r for r in stable if r['dataset']=='combined_gene'); ce=next(r for r in stable if r['dataset']=='combined_flank1Mb')
pg=next(r for r in paired if r['dataset']=='combined_gene' and r['metric']=='macro_F1')
pe=next(r for r in paired if r['dataset']=='combined_flank1Mb' and r['metric']=='macro_F1')
results=f'''3.4 Population structure, machine learning and variant prioritisation

All PCA analyses retained 2,503 participants. Initial pruning retained 203 combined gene-boundary markers (141 BRCA1 and 62 BRCA2) and 4,536 extended-region markers (2,252 BRCA1 and 2,284 BRCA2). Broader 500-kb pruning retained 88 and 1,972 markers, respectively. Extended-region PCA showed separation of AFR and EAS, with overlap among EUR, SAS and AMR (Figure 2). The leading two-dimensional extended-region subspaces were more concordant between pruning settings than gene-boundary subspaces (mean squared cosines 0.9749 and 0.7259; largest principal angles 10.92° and 35.52°, respectively). Separate-locus and pruning-sensitivity results are provided in Supplementary Figures S1–S2 and Supplementary Dataset S5. These findings describe regional population structure rather than genome-wide ancestry or five discrete ancestry groups.

Pedigree grouping produced 1,822 groups, including 610 with multiple selected participants. The fixed training set comprised 2,002 participants in 1,457 groups, while the test set comprised 501 participants in 365 groups. Test counts were 132 AFR, 69 AMR, 101 EAS, 101 EUR and 98 SAS. The five training-validation folds contained 400, 400, 399, 402 and 401 participants. Training-only tuning selected C=0.1 for all logistic models and depth 3 with 250 rounds for all XGBoost models. All 120 tuning fits and the frozen settings are documented in Supplementary Dataset S5.

For combined gene-boundary predictors, held-out accuracy was {interval('combined_gene','logistic','accuracy',True)}% for logistic regression and {interval('combined_gene','xgboost','accuracy',True)}% for XGBoost. Corresponding macro F1 scores were {interval('combined_gene','logistic','macro_F1')} and {interval('combined_gene','xgboost','macro_F1')}. Combined extended-region accuracy was {interval('combined_flank1Mb','logistic','accuracy',True)}% and {interval('combined_flank1Mb','xgboost','accuracy',True)}%, respectively, with macro F1 scores of {interval('combined_flank1Mb','logistic','macro_F1')} and {interval('combined_flank1Mb','xgboost','macro_F1')} (Table 4; Figure 3). These intervals are conditional on the fixed fitted models and split.

Separate-locus gene-boundary accuracy ranged from 76.25% to 82.83%, and extended-region accuracy ranged from 88.82% to 91.42% across the two model families. Population-specific performance and all confusion matrices are provided in Supplementary Dataset S5. Paired logistic-minus-XGBoost macro F1 differences were {float(pg['difference']):.4f} (95% CI {float(pg['CI95_lower']):.4f}–{float(pg['CI95_upper']):.4f}) for combined gene boundaries and {float(pe['difference']):.4f} (95% CI {float(pe['CI95_lower']):.4f}–{float(pe['CI95_upper']):.4f}) for combined extended regions. The latter interval included zero. No formal significance tests were performed, and no settings were retuned using held-out results.

Exact TreeSHAP contributions reconstructed 15,030 class margins across six frozen models, with maximum absolute additivity errors of 2.7 × 10⁻⁶ to 4.5 × 10⁻⁶. In training-fold analyses, {cg['variants_in_top50_all_five_folds']} variants appeared in all five combined gene-boundary top-50 lists, compared with {ce['variants_in_top50_all_five_folds']} for combined extended regions. Mean pairwise Jaccard overlaps were {float(cg['mean_pairwise_top50_Jaccard']):.4f} and {float(ce['mean_pairwise_top50_Jaccard']):.4f}, respectively. Separate-locus mean overlaps ranged from 0.7114 to 0.7803 for gene boundaries and from 0.3721 to 0.3944 for extended regions (Supplementary Figure S3; Supplementary Dataset S5). Thus, exact feature rankings varied across training folds, particularly in the larger regional inventories.

The complete training-derived candidate evidence comprised 529 model–variant records representing {unique} unique variants (Supplementary Dataset S5). All 20 variants in the balanced main-text presentation appeared in each of the five relevant training-fold top-50 lists (Table 5). Nineteen had a highest predicted VEP impact of MODIFIER and one of MODERATE; {ccre} overlapped primary cCREs, {gtex} had matched significant GTEx associations involving other eGenes, and {clin} matched ClinVar records classified as benign. The leading combined gene-boundary BRCA1 example, chr17:43102357 C>CT, had a maximum super-population ALT-frequency difference of 0.6771. The presented outside-gene BRCA2 variant chr13:31380924 T>A had a difference of 0.7102 and overlapped a distal enhancer-like cCRE. These examples illustrate population-informative genotype features and annotation context, without demonstrating BRCA-expression regulation, clinical pathogenicity or disease risk.
'''
# Put the percentage sign next to each accuracy estimate, rather than after a parenthesis.
import re
results=re.sub(r'(\d+\.\d{2}) \(95% CI (\d+\.\d{2})–(\d+\.\d{2})\)%',r'\1% (95% CI \2%–\3%)',results)
assert main_counts=={'MODIFIER':19,'MODERATE':1} and all(r['top50_training_folds']=='5' for r in main)
caption4='Table 4. Held-out five-super-population classification using combined BRCA1 and BRCA2 gene-boundary and gene-plus-1-Mb predictors. Estimates use the same 501 test participants; 95% percentile intervals use 10,000 bootstrap resamples of pedigree groups within super-populations and are conditional on the fixed fitted models and split.'
caption5='Table 5. Twenty representative population-informative BRCA-region variants selected using training-fold top-50 recurrence and mean absolute TreeSHAP. Five variants per gene and scope provide a balanced presentation rather than a global top-20 ranking. ALT-frequency differences use the full 2,503-participant cohort; SHAP contributions explain raw class margins. Predicted impact and database overlaps provide context rather than clinical or causal evidence.'
text_table4='Dataset\tModel\tFeatures\tAccuracy, % (95% CI)\tMacro F1 (95% CI)\n'
for r in table4:
    text_table4+=f"{r['Dataset']}\t{r['Model']}\t{r['Features']:,}\t{100*r['Accuracy']:.2f} ({100*r['Accuracy CI lower']:.2f}–{100*r['Accuracy CI upper']:.2f})\t{r['Macro F1']:.4f} ({r['Macro F1 CI lower']:.4f}–{r['Macro F1 CI upper']:.4f})\n"
table5_headers=['Gene','Scope','Variant (GRCh38)','Top-50 folds','Mean absolute SHAP','Maximum ALT AF difference','VEP impact','cCRE class','GTEx context','ClinVar label']
text_table5='\t'.join(table5_headers)+'\n'
for r in main:
    vals=list(r.values());vals[4]=f"{float(vals[4]):.4f}";vals[5]=f"{float(vals[5]):.4f}";text_table5+='\t'.join(vals)+'\n'
refs='''References used in Section 2.4

21. Chen T, Guestrin C. XGBoost: a scalable tree boosting system. In: Proceedings of the 22nd ACM SIGKDD International Conference on Knowledge Discovery and Data Mining. New York: ACM; 2016. p. 785–794. doi:10.1145/2939672.2939785. https://arxiv.org/abs/1603.02754
23. Lundberg SM, Lee SI. A unified approach to interpreting model predictions. Advances in Neural Information Processing Systems. 2017;30:4765–4774. https://proceedings.neurips.cc/paper_files/paper/2017/hash/8a20a8621978632d76c43dfd28b67767-Abstract.html
29. Purcell S, Neale B, Todd-Brown K, Thomas L, Ferreira MAR, Bender D, et al. PLINK: a tool set for whole-genome association and population-based linkage analyses. Am J Hum Genet. 2007;81:559–575. doi:10.1086/519795.
30. Chang CC, Chow CC, Tellier LCAM, Vattikuti S, Purcell SM, Lee JJ. Second-generation PLINK: rising to the challenge of larger and richer datasets. GigaScience. 2015;4:7. doi:10.1186/s13742-015-0047-8.
35. Pedregosa F, Varoquaux G, Gramfort A, Michel V, Thirion B, Grisel O, et al. Scikit-learn: machine learning in Python. J Mach Learn Res. 2011;12:2825–2830. https://www.jmlr.org/papers/v12/pedregosa11a.html
41. Lundberg SM, Erion G, Chen H, DeGrave A, Prutkin JM, Nair B, et al. From local explanations to global understanding with explainable AI for trees. Nat Mach Intell. 2020;2:56–67. doi:10.1038/s42256-019-0138-9. https://www.nature.com/articles/s42256-019-0138-9

Implementation documentation: PLINK2 LD pruning and PCA, https://www.cog-genomics.org/plink/2.0/ld and https://www.cog-genomics.org/plink/2.0/strat; XGBoost native contribution output, https://xgboost.readthedocs.io/en/stable/prediction.html. Accessed 9 October 2026. Software versions reported in the manuscript refer to the saved project environment, not the documentation's current release.
'''
# NIPS page ranges are inconsistently indexed; preserve the user's volume-only citation.
refs=refs.replace('2017;30:4765–4774.','2017;30.')
captions='''Figure 2. Regional principal component analysis of the combined BRCA1 and BRCA2 datasets. (a) Gene boundaries, 203 retained markers. (b) Complete genes plus 1 Mb on each side, 4,536 retained markers. Both panels use all 2,503 participants following pruning with 50-variant windows, five-variant steps and r²=0.2. Colours indicate the supplied super-population labels. PC axes show scores, without percentages of total variance explained. These are descriptive regional analyses.

Figure 3. Held-out population-label classification with frozen logistic-regression and XGBoost models. (a) Accuracy and (b) macro F1 across six predictor sets; horizontal bars show conditional 95% percentile confidence intervals from 10,000 stratified family-group bootstrap replicates. (c,d) Confusion matrices for the combined extended-region logistic-regression and XGBoost models, respectively. Cell labels give participant counts and within-true-population percentages; colours encode the same percentages. All models were tested on the same 501 participants. No test-based retuning or formal P values were used.

Supplementary Figure S1. Sensitivity of combined regional PCA to LD-pruning windows. Panels compare 50-variant and 500-kb windows for gene boundaries and extended regions, retaining 203 versus 88 and 4,536 versus 1,972 markers. The r² threshold is 0.2; step sizes are five and one variants, respectively. All analyses include 2,503 participants. PC signs and panel scales can differ; subspace comparisons in Supplementary Dataset S5 assess concordance without depending on sign.

Supplementary Figure S2. Separate-locus PCA following 500-kb-window pruning. BRCA1 and BRCA2 gene-boundary analyses retain 60 and 28 markers; extended-region analyses retain 917 and 1,055. All analyses include 2,503 participants. Supplied super-population labels are shown for descriptive interpretation.

Supplementary Figure S3. Training-fold stability of XGBoost variant rankings. (a) Mean and observed minimum-to-maximum Jaccard overlap across the ten pairs of top-50 lists from five training folds. Bars are observed ranges, not confidence intervals. (b) Numbers of variants appearing in all five top-50 lists. Only training-validation participants contributed to these rankings. Fitting folds overlap and settings were selected through the same CV scheme; stability is descriptive and does not establish independent causal signals.

Supplementary Dataset S5. Supporting population-structure, validation, classification and training-derived variant-presentation results. Worksheets contain PCA runs and subspace comparisons, eigenvalues, participant split assignments, all tuning configurations and fold scores, held-out intervals, population-specific performance, confusion matrices, paired model differences, ranking-stability summaries, fold overlaps and all 529 candidate model–variant evidence records. The 529 records represent model-specific appearances and are not 529 unique variants. Definitions and methods identify ascertainment, split, bootstrap and interpretation conventions. Individual TreeSHAP contribution archives and model objects remain in the project analysis outputs.
'''
(O/'Methods_2_4_Results_3_4.txt').write_text(methods+'\n'+results+'\n'+caption4+'\n\n'+text_table4+'\n'+caption5+'\n\n'+text_table5+'\n'+captions+'\n'+refs,encoding='utf-8')
(O/'Figure_and_Table_Captions.txt').write_text(caption4+'\n\n'+caption5+'\n\n'+captions,encoding='utf-8')
(O/'References_and_Editorial_Notes.txt').write_text(refs+'\nEditorial notes\nReference 41 is the new TreeSHAP paper, appended after the 40 references in the supplied older manuscript; reconcile all numbering against the final bibliography, including the Section 2.3 additions. Existing numbers 21, 23, 29, 30 and 35 match the supplied manuscript. Figures 2–3 and Supplementary Figures S1–S3 are proposed numbering; change them consistently if earlier figures already use these numbers. Tables 4–5 follow your Tables 1–3; Supplementary Dataset S5 follows S1, S2, Dataset S3 and Table S4. No enrichment analysis has been performed, so the older Fisher/BH claim is removed. Workbook data are descriptive exports of verified analyses, not retraining.\n',encoding='utf-8')

# Scientific vector figures, rendered at 300 dpi for image delivery.
font='Helvetica'
if Path('C:/Windows/Fonts/arial.ttf').exists():
    pdfmetrics.registerFont(TTFont('Arial','C:/Windows/Fonts/arial.ttf'));font='Arial'
def txt(c,x,y,s,size=9,align='left'):
    c.setFillColor(HexColor('#172A3A'));c.setFont(font,size)
    {'left':c.drawString,'right':c.drawRightString,'center':c.drawCentredString}[align](x,y,s)
def finish(c,name):
    c.showPage();c.save();d=pdfium.PdfDocument(str(O/'figures'/f'{name}.pdf'));p=d[0];b=p.render(scale=300/72)
    b.to_pil().save(O/'figures'/f'{name}.png');b.close();p.close();d.close()
colors={'AFR':'#0072B2','AMR':'#D55E00','EAS':'#009E73','EUR':'#CC79A7','SAS':'#E69F00'}
def scatter(c,run,x,y,w,h,title,letter):
    rows=[r for r in pca[2]['rows'] if r[0]==run];a=np.array([[r[4],r[5]] for r in rows],float)
    assert len(a)==2503
    lo=a.min(0);hi=a.max(0);pad=(hi-lo)*.07;lo-=pad;hi+=pad
    txt(c,x-42,y+h+18,letter,11);txt(c,x,y+h+18,title,9)
    c.setStrokeColor(HexColor('#8A9298'));c.setLineWidth(.5);c.line(x,y,x+w,y);c.line(x,y,x,y+h)
    for k in range(4):
        xx=x+k*w/3;yy=y+k*h/3;c.line(xx,y,xx,y-3);c.line(x,yy,x-3,yy)
        txt(c,xx,y-14,f'{lo[0]+k*(hi[0]-lo[0])/3:.2f}',7,'center');txt(c,x-5,yy-2,f'{lo[1]+k*(hi[1]-lo[1])/3:.2f}',7,'right')
    txt(c,x+w/2,y-29,'PC1 score',8,'center');c.saveState();c.translate(x-34,y+h/2);c.rotate(90);txt(c,0,0,'PC2 score',8,'center');c.restoreState()
    c.saveState();c.setFillAlpha(.58)
    for i in np.random.default_rng(20261009).permutation(len(rows)):
        q=(a[i]-lo)/(hi-lo);c.setFillColor(HexColor(colors[rows[i][3]]));c.circle(x+w*q[0],y+h*q[1],.8,stroke=0,fill=1)
    c.restoreState()
c=canvas.Canvas(str(O/'figures/Figure_2_Regional_PCA.pdf'),pagesize=(510,270))
scatter(c,'combined_gene_50variants',49,66,184,163,'Gene boundaries (203 markers)','a')
scatter(c,'combined_flank1Mb_50variants',305,66,184,163,'Gene + 1 Mb flanks (4,536 markers)','b')
for k,g in enumerate(groups):
    x=35+98*k;c.setFillColor(HexColor(colors[g]));c.circle(x,18,2.6,stroke=0,fill=1);txt(c,x+7,15,g,8)
finish(c,'Figure_2_Regional_PCA')

dsorder=['combined_gene','BRCA1_gene','BRCA2_gene','combined_flank1Mb','BRCA1_flank1Mb','BRCA2_flank1Mb']
short=['Combined gene','BRCA1 gene','BRCA2 gene','Combined + 1 Mb','BRCA1 + 1 Mb','BRCA2 + 1 Mb']
mc={'logistic':'#0072B2','xgboost':'#D55E00'}
def forest(c,metric,x,y,w,h,letter,title):
    txt(c,x-70,y+h+18,letter,11);txt(c,x,y+h+18,title,10)
    for k in range(4):
        v=.7+k*.1;xx=x+(v-.7)/.3*w;c.setStrokeColor(HexColor('#DDE2E5'));c.line(xx,y,xx,y+h);txt(c,xx,y-14,f'{v:.1f}',8,'center')
    for i,ds in enumerate(dsorder):
        yy=y+h-22-i*31;txt(c,x-6,yy-2,short[i],7.4,'right')
        for model,off in [('logistic',3.5),('xgboost',-3.5)]:
            r=C[ds,model,metric];vals=[float(r[k]) for k in ('estimate','CI95_lower','CI95_upper')];xx=[x+(v-.7)/.3*w for v in vals]
            c.setStrokeColor(HexColor(mc[model]));c.setFillColor(HexColor(mc[model]));c.setLineWidth(1.2);c.line(xx[1],yy+off,xx[2],yy+off)
            for z in xx[1:]:c.line(z,yy+off-2,z,yy+off+2)
            c.circle(xx[0],yy+off,2.4,stroke=0,fill=1)
def heat(c,model,x,y,letter):
    cm=matrices['combined_flank1Mb',model];a=cm/cm.sum(1)[:,None];size=30
    txt(c,x-44,y+166,letter,11);txt(c,x,y+166,'Logistic regression' if model=='logistic' else 'XGBoost',10)
    for i,g in enumerate(groups):
        txt(c,x-7,y+(4-i)*size+12,g,8,'right');txt(c,x+i*size+15,y-13,g,8,'center')
        for j in range(5):
            v=a[i,j];c.setFillColor(Color(1-.88*v,1-.65*v,1-.40*v));c.rect(x+j*size,y+(4-i)*size,size,size,stroke=0,fill=1)
            c.setFillColor(HexColor('#FFFFFF') if v>.7 else HexColor('#172A3A'));c.setFont(font,8);c.drawCentredString(x+j*size+15,y+(4-i)*size+17,str(cm[i,j]));c.setFont(font,6.2);c.drawCentredString(x+j*size+15,y+(4-i)*size+6,f'{v*100:.1f}%')
    txt(c,x+75,y-29,'Predicted population',8,'center');c.saveState();c.translate(x-39,y+75);c.rotate(90);txt(c,0,0,'True population',8,'center');c.restoreState()
c=canvas.Canvas(str(O/'figures/Figure_3_Heldout_Classification.pdf'),pagesize=(510,540))
forest(c,'accuracy',105,294,133,193,'a','Accuracy')
forest(c,'macro_F1',363,294,133,193,'b','Macro F1')
for i,(m,l) in enumerate([('logistic','Logistic regression'),('xgboost','XGBoost')]):
    x=142+i*140;c.setFillColor(HexColor(mc[m]));c.circle(x,265,2.4,stroke=0,fill=1);txt(c,x+7,262,l,8)
heat(c,'logistic',82,61,'c');heat(c,'xgboost',337,61,'d')
txt(c,255,13,'Combined extended-region confusion matrices; n = 501',8,'center')
finish(c,'Figure_3_Heldout_Classification')

c=canvas.Canvas(str(O/'figures/Supplementary_Figure_S3_SHAP_Stability.pdf'),pagesize=(510,280))
for ix,(x,title) in enumerate([(100,'Top-50 Jaccard overlap'),(371,'Variants in all five top-50 lists')]):
    txt(c,x-75,255,'a' if ix==0 else 'b',11);txt(c,x-10,255,title,9)
    width=133
    for k in range(5):
        v=k/4 if ix==0 else k*10;xx=x+k*width/4;c.setStrokeColor(HexColor('#E2E6E9'));c.line(xx,45,xx,230);txt(c,xx,30,f'{v:.2f}' if ix==0 else str(v),7.5,'center')
    for i,ds in enumerate(dsorder):
        r=next(t for t in stable if t['dataset']==ds);yy=218-i*29;txt(c,x-6,yy-2,short[i],7.3,'right')
        c.setFillColor(HexColor('#0072B2'));c.setStrokeColor(HexColor('#0072B2'))
        if ix==0:
            lo=float(r['minimum_pairwise_top50_Jaccard']);hi=float(r['maximum_pairwise_top50_Jaccard']);v=float(r['mean_pairwise_top50_Jaccard']);c.setLineWidth(1.4);c.line(x+lo*width,yy,x+hi*width,yy);c.circle(x+v*width,yy,2.8,fill=1,stroke=0)
        else:
            n=int(r['variants_in_top50_all_five_folds']);c.rect(x,yy-5,width*n/40,10,stroke=0,fill=1);txt(c,x+width*n/40+4,yy-2,str(n),7.5)
finish(c,'Supplementary_Figure_S3_SHAP_Stability')
for old,new in [('PCA_combined_pruning_comparison','Supplementary_Figure_S1_PCA_Pruning'),('PCA_separate_loci_500kb','Supplementary_Figure_S2_Separate_Loci_PCA')]:
    for ext in ('pdf','png'):shutil.copy2(Path('outputs/BRCA_PCA_report')/f'{old}.{ext}',O/'figures'/f'{new}.{ext}')
(O/'source_manifest.json').write_text(json.dumps(sources,indent=2))
(O/'verification_summary.json').write_text(json.dumps({'models':12,'predictions_verified':6012,'intervals_verified':48,'paired_intervals_verified':24,'main_variants':20,'candidate_model_variant_records':529,'candidate_unique_variants':unique,'main_variant_impacts':dict(main_counts),'main_cCRE_overlaps':ccre,'main_GTEx_matches':gtex,'main_ClinVar_matches':clin,'main_sheets':len(main_specs),'supplementary_sheets':len(support)},indent=2))
print('PASS: 6,012 saved predictions independently reconcile to all 12 model metrics and confusion matrices.')
print('PASS: all 48 metric intervals and 24 paired intervals reproduce from 10,000 saved bootstrap replicates.')
print(f'PASS: main tables and supporting data prepared; 529 candidate records, {unique} unique variants.')
print(f'Manuscript, captions, reference crosswalk and five PDF/PNG figures saved: {O}')
