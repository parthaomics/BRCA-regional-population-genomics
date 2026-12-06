"""Draw controlled ranking displays from verified outputs; no model fitting."""
from pathlib import Path
from copy import deepcopy
import csv,io,json,hashlib,math
from pypdf import PdfReader,PdfWriter,Transformation
from pypdf.generic import RectangleObject
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
import pypdfium2 as pdfium
from PIL import Image
from openpyxl import load_workbook
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'outputs/Controlled_Ranking_Figures_2026_12_06';OUT.mkdir(exist_ok=True)
BASE=ROOT/'outputs/Matched_Markers_2026_12_03_v2/repeated_controlled/models_and_rankings/verification'
PROJECT=Path(r'C:\BRCA_November2026\BMJCCGC')
SOURCE=PROJECT/'figures/Figure_3_Heldout_Classification_Paired_Contrasts.pdf'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def read(path):
 with path.open(newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
manifest=json.loads((BASE/'VERIFICATION.json').read_text())
for name in ['ranking_summary.tsv','ranking_difference_summary.tsv','ranking_repeat_means.tsv','ranking_repeat_differences.tsv']:
 assert sha(BASE/name)==manifest['outputs_sha256'][name],name
summary=read(BASE/'ranking_summary.tsv');diff=read(BASE/'ranking_difference_summary.tsv')
lookup={(r['regime'],r['inventory'],r['level'],r['cutoff'],r['metric']):r for r in summary}
dl={(r['regime'],r['inventory'],r['level'],r['cutoff'],r['metric']):r for r in diff}
# Cross-check every plotted absolute estimate against the current user workbook.
wb=load_workbook(PROJECT/'Sup_Fig_Tables/Supplementary_Table_S6.xlsx',read_only=True,data_only=True)
book={}
for row in wb['Ranking stability'].iter_rows(min_row=7,max_row=184,values_only=True):
 if row[0] in ['unpruned_large','unpruned_small','LD_small'] and row[4] in ['mean_Jaccard','Nogueira_stability']:
  book[tuple(row[:5])]=row
for key,r in lookup.items():
 v=book[key]
 for actual,field in zip(v[5:10],['repeats','mean','SD','minimum','maximum']):assert math.isclose(actual,float(r[field]),rel_tol=1e-13,abs_tol=1e-12),(key,field)
for name,fontfile in [('Arial','arial.ttf'),('ArialItalic','ariali.ttf')]:pdfmetrics.registerFont(TTFont(name,str(Path(r'C:\Windows\Fonts')/fontfile)))
INK=HexColor('#172A3A');GRID=HexColor('#DFE4E7');COLORS=[HexColor(x) for x in ['#0072B2','#D55E00','#009E73']]
REGIMES=['unpruned_large','unpruned_small','LD_small'];INVENTORIES=['gene','extended','flank_only']
CUTOFFS=['top5','top10','top20','top50','fraction10pct'];LABELS=['5','10','20','50','10%']
def text(c,x,y,value,size=8,anchor='left',italic=False):
 c.setFillColor(INK);c.setFont('ArialItalic' if italic else 'Arial',size)
 {'left':c.drawString,'center':c.drawCentredString,'right':c.drawRightString}[anchor](x,y,value)
def line(c,x,y,x2,y2,color=GRID,width=.5):c.setStrokeColor(color);c.setLineWidth(width);c.line(x,y,x2,y2)
def marker(c,x,y,color,kind=0,size=2.4):
 c.setStrokeColor(color);c.setFillColor(color)
 if kind==0:c.circle(x,y,size,stroke=0,fill=1)
 elif kind==1:c.rect(x-size,y-size,size*2,size*2,stroke=0,fill=1)
 else:
  path=c.beginPath();path.moveTo(x,y+size*1.2);path.lineTo(x-size*1.2,y-size);path.lineTo(x+size*1.2,y-size);path.close();c.drawPath(path,stroke=0,fill=1)
def legend(c,items,positions,y,size=8.5):
 for i,(label,x) in enumerate(zip(items,positions)):
  line(c,x,y+2,x+12,y+2,COLORS[i],1);marker(c,x+6,y+2,COLORS[i],i,2)
  text(c,x+17,y,label,size)
def raster(pdf,stem):
 document=pdfium.PdfDocument(str(pdf));paths=[]
 for i in range(len(document)):
  pg=document[i];bm=pg.render(scale=300/72);im=bm.to_pil().convert('RGB')
  name=stem if len(document)==1 else stem+('_Variants' if i==0 else '_LD_Groups')
  path=OUT/(name+'.png');im.save(path,dpi=(300,300));preview=im.copy();preview.thumbnail((1000,1200));preview.save(OUT/(name+'_preview.png'))
  paths.append(path);bm.close();pg.close()
 document.close();return paths
# Main figure: retain a-d exactly as vector source content and replace e.
before=OUT/('original_'+SOURCE.name)
if before.exists():assert sha(before)==sha(SOURCE),'Source figure changed'
else:before.write_bytes(SOURCE.read_bytes())
buf=io.BytesIO();c=canvas.Canvas(buf,pagesize=(510,700))
text(c,26,193,'e',11);text(c,255,193,'Controlled ranking stability: extended minus gene-only',10,'center')
legend(c,['801 unpruned','58 unpruned','58 LD-pruned'],[95,227,357],174,7.6)
left,right,bottom,height=80,488,58,93;ymin,ymax=-.15,.10
xp=[100,190,280,370,470];yp=lambda v:bottom+(v-ymin)/(ymax-ymin)*height
for tick in [-.10,-.05,0,.05,.10]:
 y=yp(tick);line(c,left,y,right,y);text(c,left-7,y-2.5,f'{tick:.2f}',7.2,'right')
line(c,left,bottom,left,bottom+height,HexColor('#84919A'));line(c,left,bottom,right,bottom,HexColor('#84919A'))
c.setDash(3,3);line(c,left,yp(0),right,yp(0),HexColor('#707C85'),.7);line(c,420,bottom,420,bottom+height,HexColor('#AAB3BA'));c.setDash()
mainrecords=[]
for i,regime in enumerate(REGIMES):
 vals=[]
 for k,x in zip(CUTOFFS,xp):
  r=dl[regime,'extended','variant',k,'Nogueira_stability'];value=float(r['mean']);assert int(r['repeats'])==10
  assert math.isclose(value,float(lookup[regime,'extended','variant',k,'Nogueira_stability']['mean'])-float(lookup[regime,'gene','variant',k,'Nogueira_stability']['mean']),abs_tol=1e-12)
  assert ymin<=value<=ymax;vals.append(value);mainrecords.append(r)
 for j in range(3):line(c,xp[j],yp(vals[j]),xp[j+1],yp(vals[j+1]),COLORS[i],1)
 for x,v in zip(xp,vals):marker(c,x,yp(v),COLORS[i],i,2.3)
for x,label in zip(xp,LABELS):text(c,x,44,label,7.8,'center')
c.saveState();c.translate(30,105);c.rotate(90);text(c,0,0,'Nogueira stability difference',8,'center');c.restoreState()
text(c,282,29,'Ranking cutoff',8,'center')
text(c,255,13,'Means across ten allocations; fixed explanation panel (n = 100).',7.6,'center')
c.save();buf.seek(0)
sourcepage=PdfReader(SOURCE).pages[0];assert list(map(float,sourcepage.mediabox))==[0,0,510,660]
top=deepcopy(sourcepage);top.cropbox=RectangleObject([0,170,510,660]);writer=PdfWriter();page=writer.add_blank_page(width=510,height=700)
page.merge_transformed_page(top,Transformation().translate(0,40));page.merge_page(PdfReader(buf).pages[0])
mainpdf=OUT/'Figure_3_Controlled_Ranking_Stability.pdf'
with mainpdf.open('wb') as f:writer.write(f)
mainpngs=raster(mainpdf,mainpdf.stem)
# Supplementary S3: two pages under the same figure number, for readable panels.
supppdf=OUT/'Supplementary_Figure_S3_Controlled_Ranking_Stability.pdf';c=canvas.Canvas(str(supppdf),pagesize=(640,720))
supprecords=[];missing=[]
for pageindex,level in enumerate(['variant','LD_group']):
 title='Variant-level ranking stability' if level=='variant' else 'LD-group ranking stability (continued)'
 text(c,320,690,'Supplementary Figure S3. '+title,12,'center')
 legend(c,['Gene-only','Extended region','Flank-only'],[130,275,445],661,9)
 for row,regime in enumerate(REGIMES):
  for col,metric in enumerate(['mean_Jaccard','Nogueira_stability']):
   x0=68+col*307;y0=500-row*195;width=220;h=125
   panel=chr(ord('a')+pageindex*6+row*2+col)
   text(c,x0-31,y0+h+15,panel,11)
   regime_label=['801 unpruned predictors','58 unpruned predictors','58 LD-pruned predictors'][row]
   metric_label='Jaccard overlap' if col==0 else 'Nogueira stability'
   text(c,x0+width/2,y0+h+15,regime_label+' / '+metric_label,9,'center')
   xvals=[x0+15,x0+60,x0+105,x0+150,x0+205]
   for tick in [0,.25,.5,.75,1.]:
    y=y0+tick*h;line(c,x0,y,x0+width,y);text(c,x0-7,y-3,f'{tick:.2f}',8,'right')
   line(c,x0,y0,x0,y0+h,HexColor('#84919A'));line(c,x0,y0,x0+width,y0,HexColor('#84919A'))
   c.setDash(2,3);line(c,x0+177,y0,x0+177,y0+h,HexColor('#B8C0C6'));c.setDash()
   for i,inventory in enumerate(INVENTORIES):
    previous=None
    for j,cutoff in enumerate(CUTOFFS):
     r=lookup.get((regime,inventory,level,cutoff,metric));x=xvals[j]+(i-1)*3
     if r is None:missing.append(dict(regime=regime,inventory=inventory,level=level,cutoff=cutoff,metric=metric));previous=None;continue
     value,lo,hi=[float(r[k]) for k in ['mean','minimum','maximum']];assert 0<=lo<=value<=hi<=1
     y=y0+value*h
     # Ranges describe allocation variation, not confidence intervals.
     line(c,x,y0+lo*h,x,y0+hi*h,COLORS[i],.65)
     for bound in [lo,hi]:line(c,x-2,y0+bound*h,x+2,y0+bound*h,COLORS[i],.65)
     if previous is not None and j<4:line(c,previous[0],previous[1],x,y,COLORS[i],1)
     marker(c,x,y,COLORS[i],i,2.5);previous=(x,y);supprecords.append(r)
   for x,label in zip(xvals,LABELS):text(c,x,y0-14,label,8.5,'center')
   text(c,x0+width/2,y0-29,'Ranking cutoff',9,'center')
   if level=='LD_group' and regime=='unpruned_small':text(c,x0+150,y0+8,'Gene-only: unavailable',6.7,'center')
 text(c,320,65,'Points: allocation means after averaging five panel draws. Bars: allocation min-max ranges, not confidence intervals.',8,'center')
 text(c,320,49,'Same 100 explanation participants in every refit (20 per super-population). Ten allocations are not independent replications.',8,'center')
 text(c,320,33,'10% is a separate proportional cutoff; only positive-importance entries are selected. Missing estimates are not zero.',8,'center')
 footer='LD groups are training-derived components, not independent causal signals.' if level=='LD_group' else 'High top-50 overlap in 58-predictor panels partly reflects selecting nearly the whole candidate set.'
 text(c,320,17,footer,8,'center');c.showPage()
c.save();supppngs=raster(supppdf,supppdf.stem)
# Publish-ready captions, supplied separately for manual insertion into Word.
mainlegend='Figure 3. Reference classification performance and controlled ranking stability using BRCA1 and BRCA2 predictors. (a,b) Accuracy and macro F₁ across six reference inventories. (c,d) Paired extended-minus-gene-boundary differences in accuracy (percentage points) and macro F₁ for combined reference inventories. Points and bars in a-d show estimates and 95% percentile intervals from 10,000 stratified family-bootstrap replicates, shared across inventories for paired contrasts and conditional on the fitted models and original split of 501 test participants. (e) Mean extended-minus-gene-only Nogueira stability differences across ranking cutoffs for count-matched panels, using the same 100 explanation participants. Five panel draws were averaged within each of ten controlled allocations before averaging contrasts. Positive differences favour extended panels; negative differences favour gene-only panels. The separated 10% cutoff is proportional to each panel’s eligible universe. Panel e is descriptive; allocation ranges and LD-group results are provided in Supplementary Table S6 and Supplementary Figure S3.'
supplegend='Supplementary Figure S3. Controlled ranking stability across predictor settings and cutoffs using combined BRCA1 and BRCA2 panels. Page 1 (a-f) shows variant-level stability; page 2 (g-l) shows LD-group stability. Rows represent 801 unpruned, 58 unpruned and 58 LD-pruned predictors; columns show Jaccard overlap and Nogueira chance-adjusted stability. Gene-only, extended-region and flank-only inventories are shown separately. Stability was calculated across five inner refits within each fixed panel, using the same 100 original development participants (20 per super-population); all 137 members of their families were excluded from fitting, test allocations and LD estimation. Five panel estimates were averaged within each allocation. Points show means across ten allocations; bars show observed allocation minimum-maximum ranges, not confidence intervals. Overlapping allocations and fitting partitions are not independent replications. Fixed cutoffs of 5, 10, 20 and 50 are shown alongside a separated proportional top-10% cutoff. Only positive-importance entries were selected; actual list sizes and eligible universes are reported in Supplementary Table S6. The gene-only top-50 LD-group estimate for 58 unpruned predictors is unavailable because the cutoff is infeasible. High top-50 overlap in 58-predictor panels partly reflects near-complete selection. LD components were defined using outer-training r² ≥0.8 within 1 Mb; group importance sums signed member contributions before averaging absolute values. Components are not independent causal signals. Native TreeSHAP training-cover references varied across refits.'
(OUT/'Figure_3_Controlled_Legend.txt').write_text(mainlegend+'\n',encoding='utf-8')
(OUT/'Supplementary_Figure_S3_Controlled_Legend.txt').write_text(supplegend+'\n',encoding='utf-8')
with (OUT/'plotted_estimates.tsv').open('w',newline='') as f:
 fields=['display','regime','inventory','level','cutoff','metric','mean','minimum','maximum','SD','repeats'];w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',extrasaction='ignore');w.writeheader()
 for r in mainrecords:w.writerow(dict(display='Figure3e',**r))
 for r in supprecords:w.writerow(dict(display='S3',**r))
for pdf in [mainpdf,supppdf]:
 for page in PdfReader(pdf).pages:
  assert not any('Bold' in str(font.get_object().get('/BaseFont','')) for font in page['/Resources']['/Font'].values())
report=dict(status='verified',main_source_sha256=sha(SOURCE),source_summary_sha256=sha(BASE/'ranking_summary.tsv'),source_contrasts_sha256=sha(BASE/'ranking_difference_summary.tsv'),main_contrast_points=len(mainrecords),supplementary_points=len(supprecords),supplementary_missing_estimates=missing,all_plotted_absolute_values_reconciled_with_S6=True,main_variant_contrasts_reconciled_with_absolute_means=True,no_bold_fonts=True,models_refitted=0,outputs={p.name:sha(p) for p in [mainpdf,*mainpngs,supppdf,*supppngs]})
(OUT/'verification.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
