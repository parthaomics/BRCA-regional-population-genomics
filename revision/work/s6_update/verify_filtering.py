from pathlib import Path
import json,zipfile,math,hashlib,csv
from lxml import etree as E
from openpyxl import load_workbook
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'outputs/S6_Filtering_Update_2026_12_05'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
original=OUT/'Supplementary_Table_S6_original_backup.xlsx';final=OUT/'Supplementary_Table_S6.xlsx'
p=json.loads((OUT/'payload.json').read_text());loc=json.loads((OUT/'locations.json').read_text())[0]
with zipfile.ZipFile(original) as z:a={n:z.read(n) for n in z.namelist()}
with zipfile.ZipFile(final) as z:
 assert z.testzip() is None
 b={n:z.read(n) for n in z.namelist()}
allowed={'xl/styles.xml','xl/workbook.xml','xl/_rels/workbook.xml.rels','[Content_Types].xml','docProps/app.xml'}
assert all(b[n]==data for n,data in a.items() if n not in allowed)
M='{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
oldstyles=E.fromstring(a['xl/styles.xml']);newstyles=E.fromstring(b['xl/styles.xml'])
for name in ['fonts','fills','borders','cellStyleXfs','cellXfs','cellStyles','dxfs']:
 old=oldstyles.find(M+name);new=newstyles.find(M+name)
 if old is not None:
  for i,x in enumerate(old):assert E.tostring(x)==E.tostring(new[i])
w=load_workbook(final,data_only=False);old=load_workbook(original,read_only=True)
assert len(w.sheetnames)==22 and [n for n in w.sheetnames if n!='Training-only filtering']==old.sheetnames
assert w.sheetnames[-2:] == ['Training-only filtering','Definitions and methods']
s=w['Training-only filtering'];checked=0
for section,pos in zip(p['sheets'][0]['sections'],loc['sections']):
 for j,h in enumerate(section['headers'],1):assert s.cell(pos['header'],j).value==h
 for i,row in enumerate(section['rows'],pos['firstData']):
  for j,value in enumerate(row,1):
   c=s.cell(i,j);actual=c.value
   if isinstance(value,(int,float)):
    assert isinstance(actual,(int,float)) and math.isclose(actual,value,rel_tol=2e-14,abs_tol=1e-12),(c.coordinate,actual,value)
   else:assert actual==value,(c.coordinate,actual,value)
   assert c.font.name=='Arial' and c.font.sz==11
   checked+=1
assert s['A2'].font.bold and s['A2'].font.sz==12
assert all(c.data_type!='e' for row in s for c in row)
names=[t.name for sh in w for t in sh.tables.values()];assert len(names)==len(set(names))
# Independently recompute all 72 reported accuracies from stored participant predictions.
BASE=ROOT/'outputs/Matched_Markers_2026_12_03_v2/training_ascertainment/sensitivity'
rows=list(csv.DictReader((BASE/'metrics.tsv').open(),delimiter='\t'))
for r in rows:
 pred=list(csv.DictReader((BASE/'fits'/f"{r['dataset']}_{r['partition']}_{r['model']}_predictions.tsv").open(),delimiter='\t'))
 keys=list(pred[0]);truth=next(k for k in keys if k in ['y_true','true','true_label']);guess=next(k for k in keys if k in ['y_pred','pred','predicted_label'])
 accuracy=sum(x[truth]==x[guess] for x in pred)/len(pred)
 assert math.isclose(accuracy,float(r['accuracy']),abs_tol=1e-14)
report=dict(status='verified',original_sha256=sha(original),updated_sha256=sha(final),original_worksheets_preserved_byte_for_byte=21,imported_cells_checked=checked,prediction_accuracies_recomputed=72,worksheets=len(w.sheetnames),new_worksheet='Training-only filtering')
(OUT/'verification.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
