"""Rebuild the seven controlled S6 value blocks, preserving the saved layout.

No genotype analysis or model fitting. Requires lxml; optional --check requires
openpyxl and compares all worksheet values with a supplied publication workbook.
The output must be outside the packaged assets and must not already exist.
"""
from pathlib import Path
import argparse, hashlib, json, math, posixpath, zipfile
from lxml import etree as E

ASSETS=Path(__file__).resolve().parent/'assets'
M='{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
R='{http://schemas.openxmlformats.org/officeDocument/2006/relationships}'

def address(row,col):
 s=''
 while col:col,d=divmod(col-1,26);s=chr(65+d)+s
 return s+str(row)

def repair(text):
 # Historical JSON payloads contain a small number of misdecoded punctuation
 # strings. The published workbook uses the intended Unicode characters.
 if isinstance(text,str) and any(c in text for c in ('\u00e2','\u00c2')):
  try:return text.encode('cp1252').decode('utf-8')
  except UnicodeError:pass
 return text

def main():
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument('--out',type=Path,required=True)
 ap.add_argument('--check',type=Path,help='Optional submitted S6 for cell-value reconciliation')
 a=ap.parse_args();out=a.out.resolve()
 if out.exists():raise FileExistsError('Use a new output filename; input workbooks are never overwritten.')
 if ASSETS.resolve() in out.parents:raise ValueError('Output must be outside packaged assets.')
 template=ASSETS/'S6_layout_template.xlsx'
 meta=json.loads((ASSETS/'template_provenance.json').read_text())
 assert hashlib.sha256(template.read_bytes()).hexdigest()==meta['template_sha256']
 with zipfile.ZipFile(template) as z:parts={n:z.read(n) for n in z.namelist()}
 wb=E.fromstring(parts['xl/workbook.xml']);rels=E.fromstring(parts['xl/_rels/workbook.xml.rels'])
 targets={r.get('Id'):(r.get('Target').lstrip('/') if r.get('Target').startswith('/') else posixpath.normpath(posixpath.join('xl',r.get('Target')))) for r in rels}
 sheetparts={s.get('name'):targets[s.get(R+'id')] for s in wb.find(M+'sheets')}
 count=0
 for folder in ['S6_Update_2026_12_05','S6_Filtering_Update_2026_12_05']:
  b=ASSETS/folder;payload=json.loads((b/'payload.json').read_text(encoding='utf-8'));locations=json.loads((b/'locations.json').read_text())
  for spec,loc in zip(payload['sheets'],locations):
   assert spec['name']==loc['name']
   part=sheetparts[spec['name']];xml=E.fromstring(parts[part]);data=xml.find(M+'sheetData')
   rowmap={int(r.get('r')):r for r in data}
   cells={c.get('r'):c for r in data for c in r if c.tag==M+'c'}
   for section,pos in zip(spec['sections'],loc['sections']):
    assert section['title']==pos['title']
    assert len(section['rows'])==pos['lastData']-pos['firstData']+1
    for i,record in enumerate(section['rows'],pos['firstData']):
     for j,value in enumerate(record,1):
      count+=1;ref=address(i,j);cell=cells.get(ref)
      if cell is None:
       if value is None:continue
       assert i in rowmap,'Template row absent'
       cell=E.SubElement(rowmap[i],M+'c',r=ref);cells[ref]=cell
      for child in list(cell):cell.remove(child)
      cell.attrib.pop('t',None)
      if value is None:continue
      if isinstance(value,(int,float)):
       if not math.isfinite(value):raise ValueError('Non-finite value: '+ref)
       E.SubElement(cell,M+'v').text=repr(value)
      else:
       cell.set('t','inlineStr');s=E.SubElement(cell,M+'is');t=E.SubElement(s,M+'t');t.text=repair(value)
   parts[part]=E.tostring(xml,encoding='UTF-8',xml_declaration=True,standalone=True)
 out.parent.mkdir(parents=True,exist_ok=True)
 with zipfile.ZipFile(out,'w',zipfile.ZIP_DEFLATED) as z:
  for n,b in parts.items():z.writestr(n,b)
 report=dict(status='generated',controlled_cells=count,worksheets=len(sheetparts),scope='Saved-result reporting only; no filtering, fitting, SHAP or independent validation.')
 if a.check:
  from openpyxl import load_workbook
  actual=load_workbook(out,read_only=True,data_only=True);expected=load_workbook(a.check,read_only=True,data_only=True)
  assert actual.sheetnames==expected.sheetnames
  checked=0;differences=[]
  for sn in actual.sheetnames:
   ar=list(actual[sn].values);er=list(expected[sn].values)
   for i in range(max(len(ar),len(er))):
    x=ar[i] if i<len(ar) else ();y=er[i] if i<len(er) else ()
    for j in range(max(len(x),len(y))):
     av=x[j] if j<len(x) else None;ev=y[j] if j<len(y) else None
     same=math.isclose(av,ev,rel_tol=2e-13,abs_tol=1e-12) if isinstance(av,(int,float)) and isinstance(ev,(int,float)) else av==ev
     checked+=1
     if not same:differences.append((sn,address(i+1,j+1),av,ev))
  assert not differences,differences[:10]
  report.update(status='generated and reconciled',compared_cells=checked,differences=0)
  actual.close();expected.close()
 print(json.dumps(report,indent=2))
 out.with_suffix('.verification.json').write_text(json.dumps(report,indent=2)+'\n')

if __name__=='__main__':main()
