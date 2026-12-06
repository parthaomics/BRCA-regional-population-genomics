"""Remove bold font resources only; preserve content streams and all data."""
from pathlib import Path
import hashlib,json
from pypdf import PdfReader,PdfWriter
import pypdfium2 as pdfium
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'outputs/Figure3_Regular_Weight_2026_12_05';OUT.mkdir(exist_ok=True)
SOURCE=Path(r'C:\BRCA_November2026\BMJCCGC\figures\Figure_3_Heldout_Classification_Paired_Contrasts.pdf')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
backup=OUT/'Original_bold_figure.pdf'
if backup.exists():assert sha(backup)==sha(SOURCE),'Source changed since backup'
else:backup.write_bytes(SOURCE.read_bytes())
reader=PdfReader(SOURCE);page=reader.pages[0]
original_stream=page.get_contents().get_data();original_text=page.extract_text()
fonts=page['/Resources']['/Font'];changes=[]
helvetica=next(v for v in fonts.values() if str(v.get_object().get('/BaseFont'))=='/Helvetica')
arial=next(v for v in fonts.values() if str(v.get_object().get('/BaseFont','')).endswith('+ArialMT'))
italic_before={str(k):str(v.get_object().get('/BaseFont')) for k,v in fonts.items() if 'Italic' in str(v.get_object().get('/BaseFont'))}
for key,value in list(fonts.items()):
 name=str(value.get_object().get('/BaseFont',''))
 if 'Bold' not in name:continue
 regular=helvetica if 'Helvetica' in name else arial if 'Arial-BoldMT' in name else None
 assert regular is not None,name
 fonts[key]=regular;changes.append([str(key),name,str(regular.get_object().get('/BaseFont'))])
assert changes
writer=PdfWriter();writer.add_page(page);writer.add_metadata({'/Title':'Figure 3: reference classification and paired interval contrasts'})
dest=OUT/SOURCE.name
with dest.open('wb') as f:writer.write(f)
updated=PdfReader(dest).pages[0]
assert updated.get_contents().get_data()==original_stream,'Plot or text content changed'
assert updated.extract_text()==original_text,'Extracted words or numbers changed'
assert not any('Bold' in str(v.get_object().get('/BaseFont','')) for v in updated['/Resources']['/Font'].values())
assert {str(k):str(v.get_object().get('/BaseFont')) for k,v in updated['/Resources']['/Font'].items() if 'Italic' in str(v.get_object().get('/BaseFont'))}==italic_before
doc=pdfium.PdfDocument(str(dest));pg=doc[0];bitmap=pg.render(scale=300/72);image=bitmap.to_pil().convert('RGB');image.save(dest.with_suffix('.png'),dpi=(300,300));bitmap.close();pg.close();doc.close()
preview=image.copy();preview.thumbnail((1063,1375));preview.save(OUT/'preview.png')
report=dict(status='verified',source_sha256=sha(SOURCE),updated_pdf_sha256=sha(dest),updated_png_sha256=sha(dest.with_suffix('.png')),font_resources_changed=changes,content_stream_byte_identical=True,all_words_and_numbers_unchanged=True,italic_resources_preserved=True,remaining_bold_resources=0,dimensions=list(image.size))
(OUT/'verification.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
