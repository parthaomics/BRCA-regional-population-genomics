"""Independently verify saved paired contrasts without refitting models."""
from pathlib import Path
import csv,json,hashlib
import numpy as np
from reportlab.graphics.shapes import Drawing,Line,Circle,String
from reportlab.graphics import renderPDF,renderSVG
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
pdfmetrics.registerFont(TTFont('Arial',r'C:\Windows\Fonts\arial.ttf'))
pdfmetrics.registerFont(TTFont('Arial-Bold',r'C:\Windows\Fonts\arialbd.ttf'))
ROOT=Path(__file__).resolve().parents[1];P=Path(r'C:\BRCA_November2026')
B=ROOT/'outputs/Matched_Markers_2026_12_03_v2/training_ascertainment/sensitivity/verification_bootstrap'
O=ROOT/'outputs/Primary_Interval_Contrasts_2026_12_05';O.mkdir(exist_ok=True)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
complete=json.loads((B/'COMPLETE.json').read_text())
for name,digest in complete['output_sha256'].items():assert sha(B/name)==digest,name
def read(p):return list(csv.DictReader(p.open(),delimiter='\t'))
saved=read(B/'paired_interval_contrasts.tsv');z=np.load(B/'distributions.npz')
weights=z['family_group_weights'];groups=list(z['family_group_ids']);index={str(g):i for i,g in enumerate(groups)}
assert weights.shape==(10000,365) and (weights>=0).all()
assign=read(P/'metadata/ML/splits/sample_split_assignments.tsv');test={r['IID']:r for r in assign if r['PARTITION']=='test'}
assert len(test)==501 and {r['FAMILY_GROUP'] for r in test.values()}==set(index)
classes=['AFR','AMR','EAS','EUR','SAS']
for pop in classes:
 ix=[index[g] for g in index if next(r['SUPERPOP'] for r in test.values() if r['FAMILY_GROUP']==g)==pop]
 assert (weights[:,ix].sum(axis=1)==len(ix)).all()
def score(cm):
 tp=np.diagonal(cm,axis1=-2,axis2=-1);actual=cm.sum(axis=-1);predicted=cm.sum(axis=-2)
 accuracy=tp.sum(axis=-1)/cm.sum(axis=(-2,-1))
 f1=np.divide(2*tp,actual+predicted,out=np.zeros_like(tp,dtype=float),where=actual+predicted!=0).mean(axis=-1)
 return np.stack([accuracy,f1],axis=-1)
point={};dist={}
for model in ['logistic','xgboost']:
 for scope in ['gene','flank1Mb']:
  name=f'combined_{scope}_{model}.tsv';path=P/'analysis/ML/heldout/predictions'/name
  policy=json.loads((B/'policy.json').read_text());assert sha(path)==policy['predictions_sha256']['original/'+name]
  rows=read(path);assert len(rows)==501 and {r['IID'] for r in rows}==set(test)
  cms=np.zeros((365,5,5),dtype=np.int64)
  for r in rows:
   assert r['FAMILY_GROUP']==test[r['IID']]['FAMILY_GROUP'] and r['true_superpopulation']==test[r['IID']]['SUPERPOP']
   cms[index[r['FAMILY_GROUP']],classes.index(r['true_superpopulation']),classes.index(r['predicted_superpopulation'])]+=1
  point[(model,scope)]=score(cms.sum(axis=0))
  dist[(model,scope)]=score((weights@cms.reshape(365,25)).reshape(10000,5,5))
  assert np.allclose(dist[(model,scope)],z[f'original__combined_{scope}__{model}'],atol=1e-14,rtol=0)
out=[]
for model in ['logistic','xgboost']:
 delta=point[(model,'flank1Mb')]-point[(model,'gene')]
 paired=dist[(model,'flank1Mb')]-dist[(model,'gene')]
 for j,metric in enumerate(['accuracy','macro_F1']):
  lo,hi=np.quantile(paired[:,j],[.025,.975],method='linear')
  row=next(r for r in saved if r['comparison']=='original: extended minus gene' and r['dataset']=='combined' and r['model']==model and r['metric']==metric)
  assert np.allclose([delta[j],lo,hi],[float(row[k]) for k in ['difference','CI95_lower','CI95_upper']],atol=1e-14,rtol=0)
  out.append(dict(model=model,metric=metric,difference=float(delta[j]),CI95_lower=float(lo),CI95_upper=float(hi)))
with (O/'paired_reference_contrasts.tsv').open('w',newline='') as f:
 writer=csv.DictWriter(f,fieldnames=list(out[0]),delimiter='\t');writer.writeheader();writer.writerows(out)
drawing=Drawing(810,245);colors=['#0072B2','#D55E00']
def text(x,y,value,size=10,anchor='start',font='Arial'):
 if '₁' in value:
  before,after=value.split('₁',1);parts=[(before,size,0),('1',size*.7,-size*.22),(after,size,0)]
  width=sum(pdfmetrics.stringWidth(t,font,z) for t,z,dy in parts)
  start=x-width/2 if anchor=='middle' else x-width if anchor=='end' else x
  for t,z,dy in parts:
   drawing.add(String(start,y+dy,t,fontName=font,fontSize=z,fillColor=HexColor('#20323f')))
   start+=pdfmetrics.stringWidth(t,font,z)
  return
 drawing.add(String(x,y,value,fontName=font,fontSize=size,textAnchor=anchor,fillColor=HexColor('#20323f')))
text(405,225,'Combined gene-boundary and extended-region reference inventories',13,'middle')
for j,(metric,title,label,factor,maximum) in enumerate([('accuracy','Accuracy','Accuracy difference (percentage points)',100,10),('macro_F1','Macro F₁','Macro F₁ difference',1,.1)]):
 left=120+j*405;right=left+270
 def xpos(v):return left+v/maximum*(right-left)
 text(left,195,title,12,font='Arial-Bold')
 for tick in np.linspace(0,maximum,6):
  x=xpos(tick);drawing.add(Line(x,65,x,175,strokeColor=HexColor('#e0e3e5'),strokeWidth=.5))
  text(x,48,f'{tick:.0f}' if factor==100 else f'{tick:.2f}',9,'middle')
 drawing.add(Line(left,65,left,175,strokeColor=HexColor('#555555'),strokeWidth=.8,strokeDashArray=[3,3]))
 drawing.add(Line(left,65,right,65,strokeColor=HexColor('#555555'),strokeWidth=.7))
 for i,model in enumerate(['logistic','xgboost']):
  r=next(r for r in out if r['model']==model and r['metric']==metric)
  value=r['difference']*factor;lo=r['CI95_lower']*factor;hi=r['CI95_upper']*factor;y=150-i*58;c=HexColor(colors[i])
  text(left-10,y-3,'Logistic regression' if i==0 else 'XGBoost',10,'end')
  drawing.add(Line(xpos(lo),y,xpos(hi),y,strokeColor=c,strokeWidth=1.8))
  for v in [lo,hi]:drawing.add(Line(xpos(v),y-4,xpos(v),y+4,strokeColor=c,strokeWidth=1.8))
  drawing.add(Circle(xpos(value),y,3.4,fillColor=c,strokeColor=c))
  labelvalue=f'{value:.2f} ({lo:.2f} to {hi:.2f})' if factor==100 else f'{value:.4f} ({lo:.4f} to {hi:.4f})'
  text(xpos(value),y+13,labelvalue,9,'middle')
 text((left+right)/2,29,label,10,'middle')
text(405,9,'Extended minus gene boundaries; paired 95% family-bootstrap intervals; 501 test participants; fixed models and split.',8,'middle')
renderPDF.drawToFile(drawing,str(O/'Paired_interval_contrasts_reference.pdf'))
renderSVG.drawToFile(drawing,str(O/'Paired_interval_contrasts_reference.svg'))
report=dict(status='verified',contrasts=out,bootstrap_replicates=10000,test_participants=501,test_family_groups=365,shared_weights_verified=True,original_prediction_metrics_and_saved_distributions_reproduced=True,models_refitted=0,scope='Original cohort-wide inventories, 877 versus 20943 predictors. Not count-matched or LD-controlled effects.')
(O/'verification.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
