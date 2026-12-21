"""Check scoped preservation, every imported value, Excel types and formats."""
import hashlib,json,math,re,zipfile
from pathlib import Path
from lxml import etree as E
from openpyxl import load_workbook

ROOT=Path(__file__).resolve().parents[2]/'outputs/S6_Update_2026_12_05'
digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
payload=json.loads((ROOT/'payload.json').read_text(encoding='utf-8'))
locations=json.loads((ROOT/'locations.json').read_text())
package=json.loads((ROOT/'packaging.json').read_text())
source=ROOT/'Supplementary_Table_S6_original_backup.xlsx';final=ROOT/'Supplementary_Table_S6.xlsx'
assert digest(source)==payload['source_sha256']
M='http://schemas.openxmlformats.org/spreadsheetml/2006/main';q=lambda s:'{'+M+'}'+s
with zipfile.ZipFile(source) as z:old={n:z.read(n) for n in z.namelist()}
with zipfile.ZipFile(final) as z:
 assert z.testzip() is None
 new={n:z.read(n) for n in z.namelist()}
changed=[n for n,data in old.items() if new.get(n)!=data]
allowed={'xl/workbook.xml','xl/_rels/workbook.xml.rels','[Content_Types].xml','xl/styles.xml','docProps/app.xml',package['definition_part']}
changed_tables=[n for n in changed if n.startswith('xl/tables/')]
assert len(changed_tables)==1
allowed.update(changed_tables)
assert set(changed)<=allowed,changed
for name in old:
 if name.startswith('xl/worksheets/') and name.endswith('.xml') and '/_rels/' not in name and name!=package['definition_part']:
  assert old[name]==new[name],name
oldstyles=E.fromstring(old['xl/styles.xml']);newstyles=E.fromstring(new['xl/styles.xml'])
for name in ['fonts','fills','borders','cellStyleXfs','cellXfs','cellStyles','dxfs']:
 a,b=oldstyles.find(q(name)),newstyles.find(q(name))
 if a is not None:
  assert b is not None and len(b)>=len(a)
  for i,item in enumerate(a):assert E.tostring(item)==E.tostring(b[i]),(name,i)
w=load_workbook(final,data_only=False)
assert w.sheetnames==package['final_sheet_order'] and len(w.sheetnames)==21
assert len(set(t.name for s in w for t in s.tables.values()))==sum(len(s.tables) for s in w)
assert all('A1' not in n.upper() for n in payload['sheets'] for n in [n['name']])
checked=0;numeric=0;blank=0
for spec,location in zip(payload['sheets'],locations):
 sheet=w[spec['name']]
 assert sheet['A2'].value==spec['name'] and sheet['A2'].font.name=='Arial' and sheet['A2'].font.sz==12 and sheet['A2'].font.bold
 assert sheet['A3'].value==spec['note']
 for section,position in zip(spec['sections'],location['sections']):
  assert section['title']==position['title']
  for col,header in enumerate(section['headers'],1):
   cell=sheet.cell(position['header'],col)
   assert cell.value==header and cell.font.name=='Arial' and cell.font.sz==11 and cell.font.bold
  expected_sums=[0.]*len(section['headers']);actual_sums=[0.]*len(expected_sums)
  for offset,record in enumerate(section['rows']):
   for col,expected in enumerate(record,1):
    cell=sheet.cell(position['firstData']+offset,col);actual=cell.value
    checked+=1
    if expected is None:assert actual is None;blank+=1
    elif isinstance(expected,(float,int)):
     assert isinstance(actual,(float,int)) and not isinstance(actual,bool),(sheet.title,cell.coordinate,type(actual))
     if isinstance(expected,int):assert actual==expected,(sheet.title,cell.coordinate,actual,expected)
     else:assert math.isclose(actual,expected,rel_tol=2e-14,abs_tol=1e-12),(sheet.title,cell.coordinate,actual,expected)
     expected_sums[col-1]+=expected;actual_sums[col-1]+=actual;numeric+=1
    else:assert actual==expected,(sheet.title,cell.coordinate,actual,expected)
    assert cell.font.name=='Arial' and cell.font.sz==11,(sheet.title,cell.coordinate,cell.font)
    if isinstance(actual,str):assert re.search(r'\bA1\b',actual,re.I) is None,(sheet.title,cell.coordinate,actual)
  for a,b in zip(expected_sums,actual_sums):assert math.isclose(a,b,rel_tol=5e-13,abs_tol=1e-9)
defs=w['Definitions and methods']
oldbook=load_workbook(source,data_only=False)
olddefs=oldbook['Definitions and methods']
for row in olddefs:
 for cell in row:
  current=defs[cell.coordinate]
  if cell.coordinate!='B7':assert current.value==cell.value,(cell.coordinate,'Original definition changed')
  # Compare stored style IDs directly: openpyxl synthesises merged-cell edge
  # borders on load and may choose a different duplicate border index.
oldxml=E.fromstring(old[package['definition_part']]);newxml=E.fromstring(new[package['definition_part']])
for cell in oldxml.findall('.//'+q('sheetData')+'/'+q('row')+'/'+q('c')):
 current=newxml.find('.//'+q('c')+'[@r="'+cell.get('r')+'"]')
 assert current is not None and current.get('s')==cell.get('s'),cell.get('r')
for key,dimension in olddefs.column_dimensions.items():assert defs.column_dimensions[key].width==dimension.width
for key,dimension in olddefs.row_dimensions.items():assert defs.row_dimensions[key].height==dimension.height
assert defs.freeze_panes==olddefs.freeze_panes and str(defs.merged_cells)==str(olddefs.merged_cells)
assert defs['B7'].value==payload['definitions_B7']
for row,(key,text) in enumerate(payload['definitions_additions'],20):
 assert defs.cell(row,1).value==key and defs.cell(row,2).value==text
 assert defs.cell(row,1).style_id==defs['A19'].style_id and defs.cell(row,2).style_id==defs['B19'].style_id
assert defs.tables[next(iter(defs.tables))].ref==f'A6:B{19+len(payload["definitions_additions"])}'
errors=[]
for sheet in w:
 for row in sheet:
  for cell in row:
   if cell.data_type=='e':errors.append((sheet.title,cell.coordinate,cell.value))
assert not errors,errors
assert w.calculation.calcMode=='autoNoTable' and w.calculation.iterate and w.calculation.iterateCount==100 and w.calculation.iterateDelta==.001
report=dict(status='verified',original_sha256=digest(source),updated_sha256=digest(final),
 original_worksheets_preserved_byte_for_byte=14,original_style_resources_preserved=True,
 existing_definition_rows_preserved_except_B7=True,new_sheets=[s['name'] for s in payload['sheets']],
 checked_imported_cells=checked,numeric_cells=numeric,expected_blanks_preserved=blank,
 final_worksheet_count=len(w.sheetnames),native_table_count=sum(len(s.tables) for s in w),excel_error_cells=errors,
 original_parts_modified=changed,definitions_rows_added=len(payload['definitions_additions']))
(ROOT/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
print('PASS: every imported value/type reconciles; original fourteen result sheets and style resources are unchanged.')
