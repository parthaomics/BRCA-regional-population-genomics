"""Rebuild revised Figure 3 and S3 from packaged results and source artwork.

No model fitting. Requires reportlab, pypdf, pypdfium2, Pillow, openpyxl and
lxml. The font directory must contain lawfully available Arial regular/italic.
"""
from pathlib import Path
import argparse, hashlib, json, subprocess, sys

def main():
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument('--out',type=Path,required=True)
 ap.add_argument('--font-dir',type=Path,default=Path('C:/Windows/Fonts'))
 a=ap.parse_args();out=a.out.resolve();here=Path(__file__).resolve().parent
 if out.exists() and any(out.iterdir()):raise FileExistsError('Use a new or empty output directory.')
 for n in ['arial.ttf','ariali.ttf']:
  if not (a.font_dir/n).is_file():raise FileNotFoundError(str(a.font_dir/n))
 source_pdf=here/'assets/Figure_3_Heldout_Classification_Paired_Contrasts.pdf'
 expected=json.loads((here/'assets/figure3_source_provenance.json').read_text())
 assert hashlib.sha256(source_pdf.read_bytes()).hexdigest()==expected['sha256']
 out.mkdir(parents=True,exist_ok=True)
 project=out/'_inputs';workbook=project/'Sup_Fig_Tables/Supplementary_Table_S6.xlsx'
 subprocess.run([sys.executable,str(here/'rebuild_s6.py'),'--out',str(workbook)],check=True)
 source=here.parent/'work/update_controlled_ranking_figures.py'
 code=source.read_text(encoding='utf-8')
 replacements={
  "OUT=ROOT/'outputs/Controlled_Ranking_Figures_2026_12_06';OUT.mkdir(exist_ok=True)":'OUT=Path('+repr(str(out))+');OUT.mkdir(exist_ok=True)',
  "PROJECT=Path(r'C:\\BRCA_November2026\\BMJCCGC')":'PROJECT=Path('+repr(str(project))+')',
  "SOURCE=PROJECT/'figures/Figure_3_Heldout_Classification_Paired_Contrasts.pdf'":'SOURCE=Path('+repr(str(source_pdf))+')',
  "Path(r'C:\\Windows\\Fonts')":'Path('+repr(str(a.font_dir.resolve()))+')',
 }
 for old,new in replacements.items():
  if old not in code:raise ValueError('Historical builder changed; review wrapper replacement: '+old)
  code=code.replace(old,new)
 exec(compile(code,str(source),'exec'),{'__file__':str(source),'__name__':'__main__'})

if __name__=='__main__':main()
