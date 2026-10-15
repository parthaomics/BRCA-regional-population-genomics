from pathlib import Path
import argparse, csv, hashlib, json, math
import numpy as np
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
import pypdfium2 as pdfium

parser = argparse.ArgumentParser()
parser.add_argument('--project', default='/mnt/c/BRCA_October26')
parser.add_argument('--out', default=None)
args = parser.parse_args()
p = Path(args.project)
out = Path(args.out) if args.out else p / 'analysis/PCA/report'
out.mkdir(parents=True, exist_ok=True)
sources = {}

def read(path, prefix='#'):
    sources[str(path)] = hashlib.sha256(path.read_bytes()).hexdigest()
    with path.open() as f:
        for line in f:
            if line.startswith(prefix):
                header = line.split()
                break
        else:
            raise ValueError(f'Header missing: {path}')
        rows = []
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            fields = line.split()
            if len(fields) != len(header):
                raise ValueError(f'Column count mismatch: {path}')
            rows.append(dict(zip(header, fields)))
    return rows

panel = read(p/'metadata/integrated_call_samples_v3.20130502.ALL.panel', 'sample')
assignments = {r['sample']: (r['pop'], r['super_pop']) for r in panel}
assert len(assignments) == len(panel)
runs = []
for dataset in ('gene', 'flank1Mb'):
    runs.append((f'combined_{dataset}_50variants', 'combined', dataset, '50 variants', 5,
                 p/f'analysis/PCA/combined_{dataset}_PCA',
                 p/f'analysis/PCA/combined_{dataset}_pruned'))
    for locus in ('combined', 'BRCA1', 'BRCA2'):
        base = p/f'analysis/PCA/sensitivity/{locus}_{dataset}_500kb'
        runs.append((f'{locus}_{dataset}_500kb', locus, dataset, '500 kb', 1,
                     Path(str(base)+'_PCA'), Path(str(base)+'_pruned')))

scores, run_rows, eigen_rows, marker_rows = [], [], [], []
data = {}
reference_iids = None
for run_id, locus, dataset, window, step, eigenbase, genotypebase in runs:
    vec = read(Path(str(eigenbase)+'.eigenvec'))
    by_id = {r['IID']: r for r in vec}
    if len(vec) != 2503 or len(by_id) != 2503 or 'NA20318' in by_id:
        raise ValueError('Unexpected PCA participants')
    iids = sorted(by_id)
    if reference_iids is None:
        reference_iids = iids
    elif iids != reference_iids:
        raise ValueError('Different PCA participant sets')
    psam = read(Path(str(genotypebase)+'.psam'))
    if sorted(r['IID'] for r in psam) != iids:
        raise ValueError('PCA/PSAM identity mismatch')
    x = np.array([[float(by_id[i][f'PC{k}']) for k in range(1,11)] for i in iids])
    if not np.isfinite(x).all():
        raise ValueError('Nonfinite PCA scores')
    evpath = Path(str(eigenbase)+'.eigenval')
    sources[str(evpath)] = hashlib.sha256(evpath.read_bytes()).hexdigest()
    ev = np.array([float(s) for s in evpath.read_text().split()])
    if len(ev) != 10 or not np.isfinite(ev).all() or np.any(ev <= 0):
        raise ValueError('Invalid eigenvalues')
    if np.any(np.diff(ev)>0):
        raise ValueError('Eigenvalue order')
    variants = read(Path(str(genotypebase)+'.pvar'), '#CHROM')
    if len({r['ID'] for r in variants}) != len(variants):
        raise ValueError('Duplicate marker')
    for r in variants:
        if r['ID'] != f"{r['#CHROM']}:{r['POS']}:{r['REF']}:{r['ALT']}":
            raise ValueError('Marker identity mismatch')
        marker_rows.append([run_id,r['#CHROM'],int(r['POS']),r['ID'],r['REF'],r['ALT']])
    groups = np.array([assignments[i][1] for i in iids])
    counts = {g: int(sum(groups==g)) for g in ('AFR','AMR','EAS','EUR','SAS')}
    if counts != {'AFR':660,'AMR':347,'EAS':504,'EUR':503,'SAS':489}:
        raise ValueError('Unexpected population counts')
    input_count = (877 if locus=='combined' else 579 if locus=='BRCA1' else 298) if dataset=='gene' else (20943 if locus=='combined' else 9954 if locus=='BRCA1' else 10989)
    run_rows.append([run_id,locus,'Gene boundaries' if dataset=='gene' else 'Gene + 1 Mb flanks',window,step,0.2,2503,input_count,len(variants),sum(r['#CHROM']=='17' for r in variants),sum(r['#CHROM']=='13' for r in variants)])
    for k,v in enumerate(ev,1):
        eigen_rows.append([run_id,k,float(v)])
    for n,iid in enumerate(iids):
        scores.append([run_id,iid,*assignments[iid],*map(float,x[n])])
    data[run_id] = {'x':x,'groups':groups,'ev':ev,'markers':len(variants)}

# Compare subspaces, not raw signs of individual PCs. QR centres scores;
# singular values are cosines of principal angles between equal-dimensional spaces.
comparisons=[]
for dataset in ('gene','flank1Mb'):
    pairs=[(f'combined_{dataset}_50variants',f'combined_{dataset}_500kb','Pruning window')]
    pairs += [(f'combined_{dataset}_500kb',f'{locus}_{dataset}_500kb','Separate locus') for locus in ('BRCA1','BRCA2')]
    for a,b,kind in pairs:
        for k in (2,10):
            xa=data[a]['x'][:,:k]; xb=data[b]['x'][:,:k]
            xa=xa-xa.mean(0); xb=xb-xb.mean(0)
            if np.linalg.matrix_rank(xa)!=k or np.linalg.matrix_rank(xb)!=k:
                raise ValueError('Rank-deficient PCA comparison')
            qa=np.linalg.qr(xa,mode='reduced')[0]
            qb=np.linalg.qr(xb,mode='reduced')[0]
            cosines=np.clip(np.linalg.svd(qa.T@qb,compute_uv=False),0,1)
            overlap=float(np.mean(cosines**2))
            angle=float(np.degrees(np.arccos(cosines.min())))
            # Independent trace formulation of the same overlap.
            check=float(np.sum((qa.T@qb)**2)/k)
            if not math.isclose(overlap,check,abs_tol=1e-12):
                raise ValueError('Subspace calculation did not reconcile')
            comparisons.append([kind,a,b,k,overlap,angle])

colors={'AFR':'#0072B2','AMR':'#D55E00','EAS':'#009E73','EUR':'#CC79A7','SAS':'#E69F00'}
font='Helvetica'
arial=Path('C:/Windows/Fonts/arial.ttf')
if arial.exists():
    pdfmetrics.registerFont(TTFont('Arial',str(arial)))
    font='Arial'
def figure(ids,titles,name):
    path=out/(name+'.pdf')
    c=canvas.Canvas(str(path),pagesize=(800,640))
    c.setTitle(name.replace('_',' '))
    for panel,(run_id,title,letter) in enumerate(zip(ids,titles,'ABCD')):
        d=data[run_id]
        left=65+(panel%2)*395; bottom=375-(panel//2)*290
        width=310; height=205
        c.setFillColor(HexColor('#172A3A'));c.setFont(font,11)
        c.drawString(left,bottom+height+28,f'{letter}. {title}')
        c.setFont(font,10);c.drawString(left,bottom+height+12,f'{d["markers"]:,} retained markers')
        x=d['x'];lo=x[:,:2].min(0);hi=x[:,:2].max(0)
        padding=(hi-lo)*.07;lo-=padding;hi+=padding
        c.setStrokeColor(HexColor('#444444'));c.setLineWidth(.5)
        c.line(left,bottom,left+width,bottom);c.line(left,bottom,left,bottom+height)
        for k in range(5):
            xx=left+width*k/4;yy=bottom+height*k/4
            c.line(xx,bottom,xx,bottom-4);c.line(left,yy,left-4,yy)
            c.setFont(font,9)
            c.drawCentredString(xx,bottom-17,f'{lo[0]+(hi[0]-lo[0])*k/4:.3f}')
            c.drawRightString(left-8,yy-3,f'{lo[1]+(hi[1]-lo[1])*k/4:.3f}')
        c.setFont(font,10);c.drawCentredString(left+width/2,bottom-34,'PC1 score')
        c.saveState();c.translate(left-47,bottom+height/2);c.rotate(90)
        c.drawCentredString(0,0,'PC2 score');c.restoreState()
        # Fixed shuffle for drawing order; no population is always drawn last.
        order=np.random.default_rng(20261009).permutation(2503)
        c.saveState();c.setFillAlpha(.6)
        for idx in order:
            point=(x[idx,:2]-lo)/(hi-lo)
            c.setFillColor(HexColor(colors[d['groups'][idx]]))
            c.circle(left+width*point[0],bottom+height*point[1],1.3,stroke=0,fill=1)
        c.restoreState()
    for n,(g,color) in enumerate(colors.items()):
        xx=85+n*143;c.setFillColor(HexColor(color));c.circle(xx,30,3,stroke=0,fill=1)
        c.setFillColor(HexColor('#172A3A'));c.setFont(font,10)
        c.drawString(xx+10,27,f'{g} (n={sum(data[ids[0]]["groups"]==g)})')
    c.showPage();c.save()
    pdf=pdfium.PdfDocument(str(path));page=pdf[0]
    bitmap=page.render(scale=300/72)
    bitmap.to_pil().save(out/(name+'.png'))
    bitmap.close();page.close();pdf.close()

figure(['combined_gene_50variants','combined_gene_500kb','combined_flank1Mb_50variants','combined_flank1Mb_500kb'],
       ['Combined genes: 50-variant window','Combined genes: 500-kb window','Combined extended regions: 50-variant window','Combined extended regions: 500-kb window'],
       'PCA_combined_pruning_comparison')
figure(['BRCA1_gene_500kb','BRCA2_gene_500kb','BRCA1_flank1Mb_500kb','BRCA2_flank1Mb_500kb'],
       ['BRCA1 gene','BRCA2 gene','BRCA1 + 1 Mb flanks','BRCA2 + 1 Mb flanks'],
       'PCA_separate_loci_500kb')

specs=[
 {'name':'Run summary','headers':['Run','Locus','Dataset','Pruning window','Step (variants)','r2 threshold','Participants','Input variants','Retained markers','BRCA1 markers','BRCA2 markers'],'rows':run_rows},
 {'name':'Subspace comparisons','headers':['Comparison','Run A','Run B','PCs compared','Mean squared cosine','Largest principal angle (degrees)'],'rows':comparisons},
 {'name':'PCA coordinates','headers':['Run','Individual ID','Population','Super-population']+[f'PC{k}' for k in range(1,11)],'rows':scores},
 {'name':'Eigenvalues','headers':['Run','PC','Eigenvalue'],'rows':eigen_rows},
 {'name':'Retained markers','headers':['Run','Chromosome','Position','Variant ID','REF','ALT'],'rows':marker_rows}]
(out/'workbook_data.json').write_text(json.dumps(specs,allow_nan=False))
(out/'PCA_report_source_SHA256.json').write_text(json.dumps(sources,indent=2))
with (out/'PCA_comparison_summary.tsv').open('w',newline='') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(specs[1]['headers']);w.writerows(comparisons)

methods='''PCA methods draft (PCA component of Section 2.4)
BRCA1 and BRCA2 datasets were combined separately for gene boundaries (877 variants) and gene plus 1 Mb flanks on either side (20,943 variants), retaining 2,503 participants. PLINK2 v2.0.0-a.6.9 was used for LD pruning and exact calculation of ten principal components. The initial pruning setting used 50-variant windows, five-variant steps and r2=0.2. A broader-window sensitivity analysis used 500-kb windows, one-variant steps and r2=0.2. BRCA1-only and BRCA2-only analyses used the broader-window setting. PCA scores were plotted according to the five supplied 1000 Genomes super-population labels. Concordance was assessed for the leading two- and ten-dimensional centred PCA subspaces using the mean squared cosine of their principal angles and the largest principal angle. These descriptive measures are invariant to PC sign changes and rotations within the compared subspaces. The analyses describe variation at the selected loci and are not genome-wide ancestry estimates. Pruning used the complete cohort for descriptive PCA and does not define the machine-learning feature-selection procedure. No phenotype associations or inferential tests of cluster separation were performed. Only ten eigenvalues were exported, so percentages of total variance explained were not calculated.
'''
results='''PCA results draft (PCA component of Section 3.4)
All eight PCA analyses retained 2,503 participants. Initial 50-variant-window pruning retained 203 markers for the combined gene-boundary dataset (141 BRCA1 and 62 BRCA2) and 4,536 markers for the combined extended-region dataset (2,252 BRCA1 and 2,284 BRCA2). Broader 500-kb pruning retained 88 gene-boundary markers (60 BRCA1 and 28 BRCA2) and 1,972 extended-region markers (917 BRCA1 and 1,055 BRCA2). Separate-locus analyses retained the same respective marker counts as their contributions to the combined broader-window datasets.
'''
for r in comparisons:
    if r[0]=='Pruning window' and r[3]==2:
        label='gene-boundary' if '_gene_' in r[1] else 'extended-region'
        results+=f'The leading two-dimensional {label} subspaces had a mean squared cosine of {r[4]:.4f} and a largest principal angle of {r[5]:.2f} degrees between pruning settings.\n'
results+='Visual inspection showed AFR and EAS separation in both combined extended-region analyses, with overlap among EUR, SAS and AMR. Both separate extended-region analyses showed similar broad patterns. Gene-boundary configurations changed more strongly with the pruning setting and showed substantial overlap among population labels. Concordance of the leading two extended-region PCs did not extend uniformly to all ten PCs; the ten-dimensional subspace overlap between pruning settings was 0.6146, compared with 0.4764 for gene boundaries. These findings describe regional population structure and do not establish five discrete ancestry groups, genome-wide ancestry or disease association. No machine-learning results have been generated.\n'
(out/'PCA_methods_results_draft.txt').write_text(methods+'\n'+results)
print('PASS: eight runs; all 20,024 coordinate rows linked to population labels.')
print('PASS: 80 eigenvalues and all retained marker identities exported.')
for r in comparisons:
    print(f'{r[0]} | {r[1]} vs {r[2]} | PCs={r[3]} | overlap={r[4]:.6f} | max_angle={r[5]:.3f}')
print(f'Figures, workbook input and draft text saved: {out}')
