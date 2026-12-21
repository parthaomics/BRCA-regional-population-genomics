"""Append Artifact-authored sheets while preserving original OOXML parts.

Original worksheets/tables remain byte-identical except the explicitly updated
Definitions sheet/table. Original style resources retain their indices/content.
"""
from copy import deepcopy
import json,posixpath,re,zipfile
from pathlib import Path
from lxml import etree as E

HERE=Path(__file__).resolve().parents[2]/'outputs/S6_Update_2026_12_05'
M='http://schemas.openxmlformats.org/spreadsheetml/2006/main'
R='http://schemas.openxmlformats.org/officeDocument/2006/relationships'
P='http://schemas.openxmlformats.org/package/2006/relationships'
CT='http://schemas.openxmlformats.org/package/2006/content-types'
NS={'m':M,'r':R}
q=lambda name:'{'+M+'}'+name


def parse(data):return E.fromstring(data)
def serial(node):return E.tostring(node,encoding='UTF-8',xml_declaration=True,standalone=True)
def relpath(part):return posixpath.dirname(part)+'/_rels/'+posixpath.basename(part)+'.rels'
def resolve(part,target):return target.lstrip('/') if target.startswith('/') else posixpath.normpath(posixpath.join(posixpath.dirname(part),target))


def inline(cell,text):
    for child in list(cell):cell.remove(child)
    cell.set('t','inlineStr');content=E.SubElement(cell,q('is'));t=E.SubElement(content,q('t'));t.text=text
    if text.strip()!=text:t.set('{http://www.w3.org/XML/1998/namespace}space','preserve')


def main():
    payload=json.loads((HERE/'payload.json').read_text(encoding='utf-8'))
    source=HERE/'Supplementary_Table_S6_original_backup.xlsx';donor=HERE/'new_sheets.xlsx'
    with zipfile.ZipFile(source) as z:parts={n:z.read(n) for n in z.namelist()}
    with zipfile.ZipFile(donor) as z:additions={n:z.read(n) for n in z.namelist()}
    wb=parse(parts['xl/workbook.xml']);rels=parse(parts['xl/_rels/workbook.xml.rels'])
    ct=parse(parts['[Content_Types].xml'])
    original_sheet_elements=list(wb.find(q('sheets')))
    original_names=[s.get('name') for s in original_sheet_elements]
    assert original_names[-1]=='Definitions and methods'
    targets={r.get('Id'):resolve('xl/workbook.xml',r.get('Target')) for r in rels}
    definition_part=targets[original_sheet_elements[-1].get('{'+R+'}id')]
    original_styles=parse(parts['xl/styles.xml']);new_styles=parse(additions['xl/styles.xml'])
    order=['numFmts','fonts','fills','borders','cellStyleXfs','cellXfs','cellStyles','dxfs','tableStyles','colors','extLst']
    def ensure(name):
        node=original_styles.find(q(name))
        if node is None:
            node=E.Element(q(name));index=next((i for i,c in enumerate(original_styles) if E.QName(c).localname in order and order.index(E.QName(c).localname)>order.index(name)),len(original_styles))
            original_styles.insert(index,node)
        return node
    num_map={}
    num_node=ensure('numFmts');next_num=max([163]+[int(n.get('numFmtId')) for n in num_node])+1
    for item in new_styles.find(q('numFmts')) or []:
        old_id=int(item.get('numFmtId'));n=deepcopy(item);n.set('numFmtId',str(next_num));num_map[old_id]=next_num;next_num+=1;num_node.append(n)
    num_node.set('count',str(len(num_node)))
    offsets={}
    for name in ['fonts','fills','borders']:
        destination=ensure(name);offsets[name]=len(destination)
        for node in new_styles.find(q(name)) or []:destination.append(deepcopy(node))
        destination.set('count',str(len(destination)))
    def remap_xf(node,style_offset=0):
        for attribute,resource in [('fontId','fonts'),('fillId','fills'),('borderId','borders')]:
            if node.get(attribute) is not None:node.set(attribute,str(int(node.get(attribute))+offsets[resource]))
        if node.get('numFmtId') is not None:
            number=int(node.get('numFmtId'));node.set('numFmtId',str(num_map.get(number,number)))
        if node.get('xfId') is not None:node.set('xfId',str(int(node.get('xfId'))+style_offset))
    style_xfs=ensure('cellStyleXfs');style_offset=len(style_xfs)
    for node in new_styles.find(q('cellStyleXfs')) or []:
        n=deepcopy(node);remap_xf(n);style_xfs.append(n)
    style_xfs.set('count',str(len(style_xfs)))
    cell_xfs=ensure('cellXfs');xf_offset=len(cell_xfs)
    for node in new_styles.find(q('cellXfs')):
        n=deepcopy(node);remap_xf(n,style_offset);cell_xfs.append(n)
    cell_xfs.set('count',str(len(cell_xfs)))
    # No conditional rules were authored; preserve old differential styles.
    new_dxfs=new_styles.find(q('dxfs'))
    assert new_dxfs is None or len(new_dxfs)==0
    parts['xl/styles.xml']=serial(original_styles)
    # Inline donor strings so original shared-string indices remain unchanged.
    strings=[]
    if 'xl/sharedStrings.xml' in additions:strings=list(parse(additions['xl/sharedStrings.xml']))
    donor_wb=parse(additions['xl/workbook.xml']);donor_rels=parse(additions['xl/_rels/workbook.xml.rels'])
    donor_targets={r.get('Id'):resolve('xl/workbook.xml',r.get('Target')) for r in donor_rels}
    max_sheet=max(int(s.get('sheetId')) for s in original_sheet_elements)
    max_rid=max(int(r.get('Id')[3:]) for r in rels if re.fullmatch(r'rId\d+',r.get('Id','')))
    old_table_parts=[n for n in parts if n.startswith('xl/tables/') and n.endswith('.xml')]
    max_table=max(int(parse(parts[n]).get('id')) for n in old_table_parts)
    table_style=deepcopy(parse(parts[old_table_parts[0]]).find(q('tableStyleInfo')))
    has_autofilter=parse(parts[old_table_parts[0]]).find(q('autoFilter')) is not None
    sheets=wb.find(q('sheets'));insert_at=original_names.index('Definitions and methods')
    new_names=[];new_parts=[]
    for sheet_number,donor_sheet in enumerate(donor_wb.find(q('sheets')),1):
        name=donor_sheet.get('name');assert name==payload['sheets'][sheet_number-1]['name']
        new_names.append(name)
        source_part=donor_targets[donor_sheet.get('{'+R+'}id')]
        dest_part=f'xl/worksheets/sheet{max_sheet+sheet_number}.xml'
        node=parse(additions[source_part])
        for cell in node.findall('.//'+q('c')):
            if cell.get('s') is not None:cell.set('s',str(int(cell.get('s'))+xf_offset))
            if cell.get('t')=='s':
                item=deepcopy(strings[int(cell.find(q('v')).text)]);item.tag=q('is')
                cell.remove(cell.find(q('v')));cell.set('t','inlineStr');cell.append(item)
            assert cell.find(q('f')) is None,'Unexpected formula in imported analysis values'
        for col in node.findall('.//'+q('col')):
            if col.get('style') is not None:col.set('style',str(int(col.get('style'))+xf_offset))
        for row in node.findall('.//'+q('row')):
            if row.get('s') is not None:row.set('s',str(int(row.get('s'))+xf_offset))
        donor_rel_path=relpath(source_part)
        if donor_rel_path in additions:
            sheet_rels=parse(additions[donor_rel_path])
            for relationship in sheet_rels:
                assert relationship.get('Type').endswith('/table'),'Unanticipated new worksheet relationship'
                old_target=resolve(source_part,relationship.get('Target'))
                table=parse(additions[old_target]);max_table+=1
                table.set('id',str(max_table))
                new_table_part=f'xl/tables/controls_table{max_table}.xml'
                assert new_table_part not in parts
                existing=table.find(q('tableStyleInfo'))
                if existing is not None:table.remove(existing)
                table.append(deepcopy(table_style))
                if not has_autofilter:
                    for a in table.findall(q('autoFilter')):table.remove(a)
                parts[new_table_part]=serial(table);new_parts.append(new_table_part)
                relationship.set('Target','../tables/'+posixpath.basename(new_table_part))
                E.SubElement(ct,'{'+CT+'}Override',PartName='/'+new_table_part,
                    ContentType='application/vnd.openxmlformats-officedocument.spreadsheetml.table+xml')
            parts[relpath(dest_part)]=serial(sheet_rels);new_parts.append(relpath(dest_part))
        parts[dest_part]=serial(node);new_parts.append(dest_part)
        max_rid+=1;rid='rId'+str(max_rid)
        E.SubElement(rels,'{'+P+'}Relationship',Id=rid,Type=R+'/worksheet',Target='worksheets/'+posixpath.basename(dest_part))
        sheet=E.Element(q('sheet'),name=name,sheetId=str(max_sheet+sheet_number));sheet.set('{'+R+'}id',rid)
        sheets.insert(insert_at+sheet_number-1,sheet)
        E.SubElement(ct,'{'+CT+'}Override',PartName='/'+dest_part,ContentType='application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml')
    # Keep existing sheet-indexed views/names attached to the same old sheet.
    for node in wb.findall('.//'+q('definedName')):
        if node.get('localSheetId') is not None and int(node.get('localSheetId'))>=insert_at:
            node.set('localSheetId',str(int(node.get('localSheetId'))+len(new_names)))
    for view in wb.findall('.//'+q('workbookView')):
        for attribute in ['activeTab','firstSheet']:
            if view.get(attribute) is not None and int(view.get(attribute))>=insert_at:
                view.set(attribute,str(int(view.get(attribute))+len(new_names)))
    calculation=wb.find(q('calcPr'))
    if calculation is None:calculation=E.SubElement(wb,q('calcPr'))
    calculation.set('calcMode','autoNoTable');calculation.set('iterate','1')
    calculation.set('iterateCount','100');calculation.set('iterateDelta','0.001')
    parts['xl/workbook.xml']=serial(wb);parts['xl/_rels/workbook.xml.rels']=serial(rels);parts['[Content_Types].xml']=serial(ct)
    # Update the scope description and append controlled definitions using the
    # original body-cell styles, column widths, margins and row height.
    definition=parse(parts[definition_part]);data=definition.find(q('sheetData'))
    b7=definition.find('.//'+q('c')+'[@r="B7"]');inline(b7,payload['definitions_B7'])
    template=deepcopy(data.find(q('row')+'[@r="19"]'))
    for number,(item,description) in enumerate(payload['definitions_additions'],20):
        row=deepcopy(template);row.set('r',str(number));row.set('ht','62.15');row.set('customHeight','1')
        for cell in list(row):row.remove(cell)
        for col,text in [('A',item),('B',description)]:
            base_cell=template.find(q('c')+'[@r="'+col+'19"]')
            cell=deepcopy(base_cell);cell.set('r',col+str(number));inline(cell,text);row.append(cell)
        data.append(row)
    last_row=19+len(payload['definitions_additions'])
    definition.find(q('dimension')).set('ref',f'A1:B{last_row}')
    parts[definition_part]=serial(definition)
    definition_rels=parse(parts[relpath(definition_part)])
    for relationship in definition_rels:
        if relationship.get('Type').endswith('/table'):
            table_part=resolve(definition_part,relationship.get('Target'));table=parse(parts[table_part])
            table.set('ref',f'A6:B{last_row}')
            auto=table.find(q('autoFilter'))
            if auto is not None:auto.set('ref',f'A6:B{last_row}')
            parts[table_part]=serial(table)
    if 'docProps/app.xml' in parts:
        app=parse(parts['docProps/app.xml']);vt='http://schemas.openxmlformats.org/officeDocument/2006/docPropsVTypes'
        names=[s.get('name') for s in sheets]
        title_vector=app.find('.//{*}TitlesOfParts/{'+vt+'}vector')
        if title_vector is not None:
            for child in list(title_vector):title_vector.remove(child)
            title_vector.set('size',str(len(names)))
            for name in names:E.SubElement(title_vector,'{'+vt+'}lpstr').text=name
        heading=app.find('.//{*}HeadingPairs/{'+vt+'}vector')
        if heading is not None:
            children=list(heading)
            for i in range(len(children)-1):
                if children[i].find('{'+vt+'}lpstr') is not None and children[i].find('{'+vt+'}lpstr').text=='Worksheets':
                    children[i+1].find('{'+vt+'}i4').text=str(len(names))
        parts['docProps/app.xml']=serial(app)
    final=HERE/'Supplementary_Table_S6.xlsx'
    with zipfile.ZipFile(final,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for name,content in parts.items():z.writestr(name,content)
    (HERE/'packaging.json').write_text(json.dumps(dict(original_sheets=original_names,new_sheets=new_names,
        final_sheet_order=[s.get('name') for s in sheets],definition_part=definition_part,
        new_parts=new_parts,final=str(final)),indent=2)+'\n')
    print('Packaged original15 worksheets plus6 additions. Original values/styles retained.')


if __name__=='__main__':main()
