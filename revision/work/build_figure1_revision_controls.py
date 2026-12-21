"""Vector workflow of completed analyses; original and controlled paths distinct."""
from pathlib import Path
import math,json,hashlib
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor,white
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Paragraph
from reportlab.lib.styles import ParagraphStyle
from pypdf import PdfReader
import pypdfium2 as pdfium

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'outputs/Figure1_Revision_Controls_2026_12_06';OUT.mkdir(parents=True,exist_ok=True)
NAME='Figure_1_Analytical_Workflow_Revised_Controls'
for name,file in [('Arial','arial.ttf'),('ArialItalic','ariali.ttf')]:
    pdfmetrics.registerFont(TTFont(name,str(Path('C:/Windows/Fonts')/file)))
pdfmetrics.registerFontFamily('Arial',normal='Arial',bold='Arial',italic='ArialItalic',boldItalic='ArialItalic')
W,H=720,970
c=canvas.Canvas(str(OUT/(NAME+'.pdf')),pagesize=(W,H))
c.setTitle('Completed analytical workflow: BRCA1 and BRCA2 regional population genomics')
c.setAuthor('')
ink=HexColor('#20323f');edge=HexColor('#7a8790')
body=ParagraphStyle('body',fontName='Arial',fontSize=10,leading=12.5,textColor=ink,alignment=1)
heading=ParagraphStyle('head',parent=body,fontSize=11,leading=14)
labels=ParagraphStyle('label',parent=body,fontSize=11.4,leading=14)
layout=[]
def paragraph(text,x,top,w,style=body):
    p=Paragraph(text,style);_,h=p.wrap(w,500);p.drawOn(c,x,top-h);return h
def box(x,y,w,h,title,text,dashed=False):
    c.setFillColor(white);c.setStrokeColor(edge);c.setLineWidth(.7)
    if dashed:c.setDash(3,2)
    c.roundRect(x,y,w,h,5,stroke=1,fill=1);c.setDash()
    th=paragraph(title,x+9,y+h-9,w-18,heading)
    bh=paragraph(text,x+11,y+h-15-th,w-22)
    assert 15+th+bh<=h-7,(title,h,th,bh)
    layout.append(dict(title=title,body=text,x=x,y=y,width=w,height=h,text_height=15+th+bh))
def path(points):
    c.setStrokeColor(edge);c.setLineWidth(.8)
    for (x,y),(xx,yy) in zip(points,points[1:]):c.line(x,y,xx,yy)
    (x,y),(xx,yy)=points[-2:];a=math.atan2(yy-y,xx-x)
    for d in [-.48,.48]:c.line(xx,yy,xx-5*math.cos(a+d),yy-5*math.sin(a+d))

box(90,870,540,74,'High-coverage 1000 Genomes data',
    'GRCh38 chromosomes 13 and 17; five super-populations<br/>Quality control and documented pedigree groups<br/>2,503 selected participants')
path([(360,870),(360,852)])
box(90,786,540,66,'Fixed genomic intervals',
    '<i>BRCA1</i> and <i>BRCA2</i> gene boundaries and ±1 Mb regions<br/>Reference inventories and pre-MAF candidates retained separately')
path([(90,819),(20,819),(20,710),(30,710)])
path([(630,819),(700,819),(700,710),(690,710)])
paragraph('a  Reference prediction analysis',30,778,320,labels)
paragraph('b  Controlled revision analyses',370,778,320,labels)

box(30,658,320,104,'Original pedigree-aware allocation',
    'Cohort-wide variant ascertainment<br/>877 gene-boundary / 20,943 extended predictors<br/>2,002 training / 501 test participants<br/>Five group-preserving training folds')
box(370,658,320,104,'Reserve the explanation families',
    'Select 100 original training participants<br/>20 per super-population<br/>Exclude all 137 family members from<br/>controlled fitting, LD estimation and test sets')
path([(190,658),(190,640)]);path([(530,658),(530,640)])
box(30,554,320,86,'Training-only tuning and preprocessing',
    'Logistic regression and XGBoost<br/>Select settings by five-fold macro <i>F</i><sub>1</sub><br/>Freeze selected settings before test evaluation')
box(370,554,320,86,'Repeated family-aware allocations',
    '2,366 active participants; ten allocations<br/>Five whole-family inner folds per allocation<br/>Reuse frozen settings; no additional tuning')
path([(190,554),(190,536)]);path([(530,554),(530,536)])
box(30,447,320,89,'Reference test evaluation',
    'Frozen-model predictions on 501 participants<br/>Accuracy, macro <i>F</i><sub>1</sub> and paired interval contrasts<br/>Shared stratified family-bootstrap weights<br/>95% intervals conditional on models and split')
box(370,447,320,89,'Training-derived eligibility and LD',
    'Pre-MAF candidates: MAF and missingness<br/>within outer and inner fitting partitions<br/>Intersect eligible sets; training-only preprocessing<br/>LD pruning within fitting partitions')
path([(530,447),(530,429)])
box(30,340,320,89,'Reference ranking and candidate selection',
    'XGBoost training-fold refits<br/>TreeSHAP on changing validation participants<br/>Top-50 overlap and recurrence<br/>20 representative variants; annotations added later')
# Reference ranking is derived from training refits, not test evaluation.
path([(350,597),(359,597),(359,384),(350,384)])
box(370,340,320,89,'Repeated matched-count panels',
    'Gene-only, extended-region and flank-only<br/>801 or 58 unpruned predictors; 58 LD-pruned<br/>Preserved locus quotas; five draws per setting<br/>Training-set MAF and LD distributions')

# Evaluation and ranking branch from panel construction; neither feeds the other.
path([(530,340),(530,322)])
box(370,218,320,104,'Outer-test classification and contrasts',
    'Logistic regression and XGBoost predictions<br/>Paired extended/flank-only minus gene effects<br/>Shared family-bootstrap weights within allocation<br/>Panel-draw and allocation variation kept separate')
path([(690,384),(704,384),(704,140),(690,140)])
box(370,86,320,108,'Fixed-panel ranking sensitivities',
    'Five XGBoost refits; same 100 explanations<br/>Variant and training-derived LD-group rankings<br/>Top-5, 10, 20, 50 and 10%, where feasible<br/>Jaccard and Nogueira chance-adjusted stability')

# These parallel analyses are intentionally not sequenced after test evaluation.
box(30,218,320,104,'Parallel descriptive regional context',
    'Allele frequencies, pairwise <i>F</i><sub>ST</sub>, LD and haplotypes<br/>PCA and pruning sensitivity<br/>500 kb flanks, HWE and marker sensitivities<br/>VEP, ClinVar, ENCODE, GTEx and gnomAD',True)
box(30,86,320,108,'Separate ascertainment sensitivity',
    'Recalculate MAF/missingness within each<br/>original fitting partition; apply to validation/test<br/>Training-only preprocessing; frozen settings<br/>Reuse the inspected test set: sensitivity evidence',True)
paragraph('All displayed analyses were completed. Control-region and other unperformed extensions are omitted.',30,63,660,body)
paragraph('Test results do not determine panel draws, tuning or candidate selection. Training-cover references vary by refit.',30,44,660,body)
c.save()
pdf=PdfReader(OUT/(NAME+'.pdf'));text=pdf.pages[0].extract_text()
assert len(pdf.pages)==1
for term in ['801','58','137','2,366','Nogueira','ascertainment','bootstrap']:
    assert term in text,term
# Every embedded font uses regular/italic faces; no bold faces are registered.
fonts=[]
for ref in pdf.pages[0]['/Resources']['/Font'].values():
    font=str(ref.get_object().get('/BaseFont',''));fonts.append(font);assert 'Bold' not in font,font
doc=pdfium.PdfDocument(str(OUT/(NAME+'.pdf')))
doc[0].render(scale=300/72).to_pil().save(OUT/(NAME+'.png'),dpi=(300,300))
doc[0].render(scale=1.5).to_pil().save(OUT/'preview.png')
legend='''Figure 1. Completed workflow for population-genomic analyses within and around BRCA1 and BRCA2. (a) Reference analyses used cohort-wide ascertainment, pedigree-aware splitting and training-only model selection. Test evaluation and training-fold ranking were separate; representative variants were selected from training-fold evidence. Dashed boxes show parallel regional analyses and a separate training-only ascertainment sensitivity reusing the inspected test set. (b) Controlled analyses reserved explanation families before repeated allocations and used training-derived eligibility, LD handling, matched predictor counts and frozen settings. Classification contrasts and fixed-panel ranking sensitivities were evaluated separately. The same 100 explanation participants were used across controlled refits, although native TreeSHAP training-cover references varied. Panel-draw variation, allocation variation and conditional bootstrap uncertainty were distinguished. Unperformed extensions are omitted. LD, linkage disequilibrium; PCA, principal component analysis; HWE, Hardy-Weinberg equilibrium; MAF, minor allele frequency; SHAP, SHapley Additive exPlanations.'''
(OUT/'Figure_1_Revised_Legend.txt').write_text(legend,encoding='utf-8')
ready=ROOT/'outputs/Matched_Markers_2026_12_03_v2/repeated_controlled/PREPARATION_COMPLETE.json'
data=json.loads(ready.read_text())
assert data['active_participants']==2366 and data['fixed_explanation']==100 and data['globally_excluded_family_members']==137
assert data['total_features']=={'unpruned_large':801,'small':58}
(OUT/'verification.json').write_text(json.dumps(dict(status='generated; visual inspection required',pages=1,fonts=fonts,boxes=layout,figure_sha256=hashlib.sha256((OUT/(NAME+'.pdf')).read_bytes()).hexdigest(),controlled_count_source_sha256=hashlib.sha256(ready.read_bytes()).hexdigest(),analysis_data_changed=False),indent=2)+'\n')
print(str(OUT.resolve()))
