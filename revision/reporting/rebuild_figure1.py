"""Run the preserved Figure 1 builder with explicit output/font directories."""
from pathlib import Path
import argparse

def main():
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument('--out',type=Path,required=True)
 ap.add_argument('--font-dir',type=Path,default=Path('C:/Windows/Fonts'),help='Directory containing arial.ttf and ariali.ttf; fonts are not redistributed.')
 a=ap.parse_args();out=a.out.resolve()
 if out.exists() and any(out.iterdir()):raise FileExistsError('Use a new or empty output directory.')
 for n in ['arial.ttf','ariali.ttf']:
  if not (a.font_dir/n).is_file():raise FileNotFoundError(str(a.font_dir/n))
 source=Path(__file__).resolve().parents[1]/'work/build_figure1_revision_controls.py'
 code=source.read_text(encoding='utf-8')
 old="OUT=ROOT/'outputs/Figure1_Revision_Controls_2026_12_06';OUT.mkdir(parents=True,exist_ok=True)"
 assert old in code
 code=code.replace(old,'OUT=Path('+repr(str(out))+');OUT.mkdir(parents=True,exist_ok=True)')
 code=code.replace("Path('C:/Windows/Fonts')",'Path('+repr(str(a.font_dir.resolve()))+')')
 exec(compile(code,str(source),'exec'),{'__file__':str(source),'__name__':'__main__'})

if __name__=='__main__':main()
