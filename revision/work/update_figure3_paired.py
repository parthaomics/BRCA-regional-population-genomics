"""Update the latest vector figure and its DOCX image without refitting models."""
from pathlib import Path
from copy import deepcopy
import io,json,hashlib,zipfile,csv,re
from pypdf import PdfReader,PdfWriter,Transformation
from pypdf.generic import RectangleObject
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor,white
import pypdfium2 as pdfium
from PIL import Image
from docx import Document
from lxml import etree as E
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'outputs/Figure3_Paired_Contrasts_2026_12_05';OUT.mkdir(exist_ok=True)
SOURCE=Path(r'C:\BRCA_November2026\BMJCCGC\figures\Figure_3_Heldout_Classification_Italic_Genes.pdf')
DOC=Path(r'C:\BRCA_November2026\BMJCCGC\Final_Version_05_12_2026.docx')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
for path in [SOURCE,DOC]:
 backup=OUT/('original_'+path.name)
 if backup.exists():assert sha(backup)==sha(path),'Source changed since backup'
 else:backup.write_bytes(path.read_bytes())
verification=json.loads((ROOT/'outputs/Primary_Interval_Contrasts_2026_12_05/verification.json').read_text())
assert verification['status']=='verified' and verification['shared_weights_verified'] and verification['models_refitted']==0
rows=verification['contrasts']
for name,file in [('Arial','arial.ttf'),('Arial-Italic','ariali.ttf'),('Arial-Bold','arialbd.ttf')]:pdfmetrics.registerFont(TTFont(name,str(Path(r'C:\Windows\Fonts')/file)))
INK=HexColor('#172A3A');BLUE=HexColor('#0072B2');ORANGE=HexColor('#D55E00')
buf=io.BytesIO();c=canvas.Canvas(buf,pagesize=(510,660))
def text(x,y,value,size=8,center=False,font='Arial'):
 c.setFillColor(INK);c.setFont(font,size)
 (c.drawCentredString if center else c.drawString)(x,y,value)
def scientific(x,y,before,after='',size=9.5,center=False):
 width=pdfmetrics.stringWidth(before,'Arial',size)+pdfmetrics.stringWidth('F','Arial-Italic',size)+pdfmetrics.stringWidth('1','Arial',size*.7)+pdfmetrics.stringWidth(after,'Arial',size)
 if center:x-=width/2
 text(x,y,before,size);x+=pdfmetrics.stringWidth(before,'Arial',size)
 text(x,y,'F',size,font='Arial-Italic');x+=pdfmetrics.stringWidth('F','Arial-Italic',size)
 text(x,y-size*.25,'1',size*.7);x+=pdfmetrics.stringWidth('1','Arial',size*.7)
 text(x,y,after,size)
def line(x,y,x2,y2,col,width=.7):c.setStrokeColor(col);c.setLineWidth(width);c.line(x,y,x2,y2)
for j,(metric,title,factor,maximum) in enumerate([('accuracy','Paired accuracy difference',100,10),('macro_F1','Paired macro ',1,.1)]):
 origin=115+258*j;width=112
 text(26+258*j,345,'cd'[j],11)
 if j==0:text(origin+width/2,345,title,9.2,True)
 else:scientific(origin+width/2,345,title,' difference',9.2,True)
 for tick in [0,maximum*.2,maximum*.4,maximum*.6,maximum*.8,maximum]:
  x=origin+tick/maximum*width
  line(x,205,x,325,HexColor('#DCE1E5'),.5)
  text(x,193,f'{tick:.0f}' if factor==100 else f'{tick:.2f}',7,True)
 c.setDash(3,3);line(origin,205,origin,325,HexColor('#555555'));c.setDash()
 line(origin,205,origin+width,205,HexColor('#78848F'))
 for i,(model,color,label) in enumerate([('logistic',BLUE,'Logistic regression'),('xgboost',ORANGE,'XGBoost')]):
  r=next(r for r in rows if r['model']==model and r['metric']==metric);y=300-i*58
  value,lo,hi=[r[k]*factor for k in ['difference','CI95_lower','CI95_upper']]
  xpos=lambda v:origin+v/maximum*width
  c.setFont('Arial',7.4);c.setFillColor(INK);c.drawRightString(origin-7,y-2,label)
  line(xpos(lo),y,xpos(hi),y,color,1.3)
  for v in [lo,hi]:line(xpos(v),y-3,xpos(v),y+3,color,1.2)
  c.setFillColor(color);c.circle(xpos(value),y,2.4,stroke=0,fill=1)
  label=f'{value:.2f} ({lo:.2f} to {hi:.2f})' if factor==100 else f'{value:.4f} ({lo:.4f} to {hi:.4f})'
  text(origin+width/2,y+14,label,7.4,True)
 text(origin+width/2,179,'Difference (percentage points)' if factor==100 else 'Difference',7.6,True)
# Qualify the retained original ranking comparison rather than imply controls.
c.setFillColor(white);c.rect(40,145,465,19,stroke=0,fill=1);c.rect(40,42,465,20,stroke=0,fill=1)
text(255,151,'Reference comparison: combined XGBoost models',9.5,True)
text(255,48,'Reference comparison: predictor counts and LD differ',8.5,True,font='Arial-Bold')
c.save();buf.seek(0)
original=PdfReader(SOURCE).pages[0];assert list(map(float,original.mediabox))==[0,0,510,710]
writer=PdfWriter();page=writer.add_blank_page(width=510,height=660)
top=deepcopy(original);top.cropbox=RectangleObject([0,420,510,710]);page.merge_transformed_page(top,Transformation().translate(0,-50))
bottom=deepcopy(original);bottom.cropbox=RectangleObject([0,0,510,170]);page.merge_page(bottom)
page.merge_page(PdfReader(buf).pages[0]);writer.add_metadata({'/Title':'Figure 3: reference classification and paired interval contrasts'})
pdf=OUT/'Figure_3_Heldout_Classification_Paired_Contrasts.pdf'
with pdf.open('wb') as f:writer.write(f)
pd=pdfium.PdfDocument(str(pdf));pg=pd[0];bitmap=pg.render(scale=300/72);image=bitmap.to_pil().convert('RGB');image.save(pdf.with_suffix('.png'),dpi=(300,300));bitmap.close();pg.close();pd.close()
preview=image.copy();preview.thumbnail((1063,1375));preview.save(OUT/'preview.png')
legend='Figure 3: Reference super-population classification and paired interval contrasts using BRCA1 and BRCA2 predictors. (a,b) Accuracy and macro F1 across six reference inventories, with 95% confidence intervals. (c,d) Paired extended-minus-gene differences in accuracy (percentage points) and macro F1 for combined inventories. All models used the same 501 test participants; intervals use 10,000 stratified family-group bootstrap resamples, shared across inventories and conditional on the fitted models and split. (e) Reference combined-XGBoost accuracy and mean pairwise top-50 Jaccard overlap across five training-validation folds. Predictor counts and LD were not controlled in this reference comparison.'
(OUT/'Figure_3_Legend.txt').write_text(legend+'\n',encoding='utf-8')
# Locate the embedded figure by its relationship and caption, not image number.
with zipfile.ZipFile(DOC) as z:parts={n:z.read(n) for n in z.namelist()}
W='http://schemas.openxmlformats.org/wordprocessingml/2006/main';A='http://schemas.openxmlformats.org/drawingml/2006/main';R='http://schemas.openxmlformats.org/officeDocument/2006/relationships'
WP='http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing';NS={'w':W,'a':A,'r':R,'wp':WP}
root=E.fromstring(parts['word/document.xml']);ps=root.findall('.//{'+W+'}body/{'+W+'}p')
paragraphtext=lambda p:''.join(p.itertext()) if False else ''.join(p.xpath('.//w:t/text()',namespaces=NS))
captions=[p for p in ps if paragraphtext(p).startswith('Figure 3:')];assert len(captions)==1
caption=captions[0];idx=ps.index(caption)
figurep=next(p for p in reversed(ps[:idx]) if p.find('.//{'+A+'}blip') is not None)
blips=figurep.findall('.//{'+A+'}blip');assert len(blips)==1
rid=blips[0].get('{'+R+'}embed');rels=E.fromstring(parts['word/_rels/document.xml.rels'])
rel=next(r for r in rels if r.get('Id')==rid);media='word/'+rel.get('Target').lstrip('/')
assert media.endswith('.png');parts[media]=pdf.with_suffix('.png').read_bytes()
for extent in figurep.findall('.//{'+WP+'}extent')+figurep.findall('.//{'+A+'}xfrm/{'+A+'}ext'):
 cx=int(extent.get('cx'));extent.set('cy',str(round(cx*660/510)))
# Preserve the caption paragraph/run styling and use explicit scientific runs.
props=deepcopy(caption.find('{'+W+'}pPr'));first=caption.find('{'+W+'}r');rp=deepcopy(first.find('{'+W+'}rPr')) if first is not None else None
for child in list(caption):caption.remove(child)
if props is not None:caption.append(props)
for token in re.split(r'(BRCA1|BRCA2|F1)',legend):
 if not token:continue
 spans=[('F',True,False),('1',False,True)] if token=='F1' else [(token,token in ['BRCA1','BRCA2'],False)]
 for content,italic,sub in spans:
  run=E.SubElement(caption,'{'+W+'}r');pr=deepcopy(rp) if rp is not None else E.Element('{'+W+'}rPr')
  for item in pr.findall('{'+W+'}i')+pr.findall('{'+W+'}vertAlign'):pr.remove(item)
  if italic:E.SubElement(pr,'{'+W+'}i')
  if sub:E.SubElement(pr,'{'+W+'}vertAlign',{'{'+W+'}val':'subscript'})
  run.append(pr);t=E.SubElement(run,'{'+W+'}t');t.set('{http://www.w3.org/XML/1998/namespace}space','preserve');t.text=content
# Only the existing confusion-matrix results citation changes.
changes=0
for p in ps:
 if 'AMR participants predicted as EUR' in paragraphtext(p):
  nodes=p.findall('.//{'+W+'}t');joined=''.join(n.text or '' for n in nodes);old='(Figure 3c,d)';new='(Supplementary Table S6, “Confusion matrices”)'
  assert old in joined
  start=joined.index(old);end=start+len(old);offset=0;inserted=False
  for node in nodes:
   txt=node.text or '';a,b=offset,offset+len(txt);offset=b
   if b<=start or a>=end:continue
   node.text=txt[:max(0,start-a)]+(new if not inserted else '')+txt[max(0,end-a):];inserted=True
  changes+=1
assert changes==1
parts['word/document.xml']=E.tostring(root,encoding='UTF-8',xml_declaration=True,standalone=True)
dest=OUT/DOC.name
with zipfile.ZipFile(dest,'w',compression=zipfile.ZIP_DEFLATED) as z:
 for name,data in parts.items():z.writestr(name,data)
before=Document(DOC);after=Document(dest)
assert len(before.paragraphs)==len(after.paragraphs)
diffs=[(i,x.text,y.text) for i,(x,y) in enumerate(zip(before.paragraphs,after.paragraphs)) if x.text!=y.text];assert len(diffs)==2
assert [[c.text for r in t.rows for c in r.cells] for t in before.tables]==[[c.text for r in t.rows for c in r.cells] for t in after.tables]
report=dict(source_pdf=str(SOURCE),source_pdf_sha256=sha(SOURCE),source_docx_sha256=sha(DOC),updated_pdf_sha256=sha(pdf),updated_png_sha256=sha(pdf.with_suffix('.png')),updated_docx_sha256=sha(dest),page_size_points=[510,660],PNG_dimensions=list(image.size),new_panel_values=rows,models_refitted=0,changed_docx_paragraphs=[i for i,x,y in diffs],all_tables_unchanged=True,changed_media=media,scope='Panels a/b reuse latest vector source. Panels c/d show verified paired reference contrasts. Panel e retains original values with reference qualification; controlled-ranking redesign remains separate.')
(OUT/'verification.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
