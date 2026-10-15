"""Redraw the manuscript data figures from frozen numerical results.

No model is fitted. PCA coordinates are plotted without sign alignment or
rescaling. ReportLab writes vector PDFs; pypdfium2 exports 300-dpi PNGs.
"""
import argparse
import csv
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor, Color, white
import pypdfium2 as pdfium

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'reference_results'
CLASSES=['AFR','AMR','EAS','EUR','SAS']
COLORS=['#0072B2','#D55E00','#009E73','#CC79A7','#E69F00']
INK=HexColor('#243746')
DATASETS=['combined_gene','BRCA1_gene','BRCA2_gene',
          'combined_flank1Mb','BRCA1_flank1Mb','BRCA2_flank1Mb']
LABELS=['Combined gene','BRCA1 gene','BRCA2 gene',
        'Combined + 1 Mb','BRCA1 + 1 Mb','BRCA2 + 1 Mb']

def read(path):
    with path.open(newline='',encoding='utf-8-sig') as f:
        return list(csv.DictReader(f,delimiter='\t'))

def text(c,x,y,s,size=9,center=False,bold=False):
    c.setFillColor(INK);c.setFont('Helvetica-Bold' if bold else 'Helvetica',size)
    (c.drawCentredString if center else c.drawString)(x,y,str(s))

def line(c,x,y,x2,y2,color='#B9C3CC',width=.5):
    c.setStrokeColor(HexColor(color));c.setLineWidth(width);c.line(x,y,x2,y2)

def finish(c,path):
    c.save()
    document=pdfium.PdfDocument(str(path))
    page=document[0]
    bitmap=page.render(scale=300/72)
    image=bitmap.to_pil();image.save(path.with_suffix('.png'),dpi=(300,300))
    bitmap.close();page.close();document.close()
    print(path)

def pca_panel(c,relative,box,title,markers,labels):
    x,y,w,h=box
    points=read(DATA/'analysis/PCA'/relative)
    if len(points)!=2503 or len({r['IID'] for r in points})!=2503:
        raise ValueError('Unexpected PCA participant count')
    xs=[float(r['PC1']) for r in points];ys=[float(r['PC2']) for r in points]
    xmin,xmax=min(xs),max(xs);ymin,ymax=min(ys),max(ys)
    padx=(xmax-xmin)*.05;pady=(ymax-ymin)*.05
    xmin-=padx;xmax+=padx;ymin-=pady;ymax+=pady
    text(c,x,y+h+25,title,10)
    text(c,x,y+h+11,f'{markers:,} retained markers',9)
    line(c,x,y,x+w,y);line(c,x,y,x,y+h)
    for j in range(5):
        xx=x+j*w/4;yy=y+j*h/4
        line(c,xx,y,xx,y-3);line(c,x-3,yy,x,yy)
        text(c,xx,y-14,f'{xmin+j*(xmax-xmin)/4:.3f}',7,True)
        text(c,x-30,yy-2,f'{ymin+j*(ymax-ymin)/4:.3f}',7)
    text(c,x+w/2,y-31,'PC1 score',9,True)
    c.saveState();c.translate(x-41,y+h/2);c.rotate(90)
    text(c,0,0,'PC2 score',9,True);c.restoreState()
    for pop,col in zip(CLASSES,COLORS):
        c.setFillColor(HexColor(col))
        for r in points:
            if labels[r['IID']]!=pop:continue
            px=x+(float(r['PC1'])-xmin)/(xmax-xmin)*w
            py=y+(float(r['PC2'])-ymin)/(ymax-ymin)*h
            c.circle(px,py,.72,stroke=0,fill=1)

def legend(c,width,y):
    counts=[660,347,504,503,489]
    for j,(pop,col,n) in enumerate(zip(CLASSES,COLORS,counts)):
        x=65+j*(width-100)/5
        c.setFillColor(HexColor(col));c.circle(x,y,2.1,stroke=0,fill=1)
        text(c,x+7,y-3,f'{pop} (n={n})',8)

def plot_pca(out):
    labels={r['IID']:r['SUPERPOP'] for r in read(
        ROOT/'provenance/metadata/ML/splits/sample_split_assignments.tsv')}
    path=out/'Figure_2_Regional_PCA.pdf'
    c=canvas.Canvas(str(path),pagesize=(680,335))
    pca_panel(c,'combined_gene_PCA.eigenvec',(55,65,265,215),
              'a  Gene boundaries',203,labels)
    pca_panel(c,'combined_flank1Mb_PCA.eigenvec',(395,65,265,215),
              'b  Gene + 1 Mb flanks',4536,labels)
    legend(c,680,15);finish(c,path)
    specs=[
        ('Supplementary_Figure_S1_PCA_Pruning',[
         ('combined_gene_PCA.eigenvec','A  Combined genes: 50-variant window',203),
         ('sensitivity/combined_gene_500kb_PCA.eigenvec','B  Combined genes: 500-kb window',88),
         ('combined_flank1Mb_PCA.eigenvec','C  Extended regions: 50-variant window',4536),
         ('sensitivity/combined_flank1Mb_500kb_PCA.eigenvec','D  Extended regions: 500-kb window',1972)]),
        ('Supplementary_Figure_S2_Separate_Loci_PCA',[
         ('sensitivity/BRCA1_gene_500kb_PCA.eigenvec','A  BRCA1 gene',60),
         ('sensitivity/BRCA2_gene_500kb_PCA.eigenvec','B  BRCA2 gene',28),
         ('sensitivity/BRCA1_flank1Mb_500kb_PCA.eigenvec','C  BRCA1 + 1 Mb flanks',917),
         ('sensitivity/BRCA2_flank1Mb_500kb_PCA.eigenvec','D  BRCA2 + 1 Mb flanks',1055)])]
    for name,panels in specs:
        path=out/(name+'.pdf');c=canvas.Canvas(str(path),pagesize=(700,570))
        for j,(relative,title,n) in enumerate(panels):
            pca_panel(c,relative,(60+(j%2)*345,325-(j//2)*265,275,185),title,n,labels)
        legend(c,700,12);finish(c,path)

def plot_performance(out):
    h=DATA/'analysis/ML/heldout'
    ci=read(h/'bootstrap/heldout_metric_CIs.tsv')
    lookup={(r['dataset'],r['model'],r['metric']):r for r in ci}
    stable={r['dataset']:r for r in read(DATA/'analysis/ML/SHAP_stability/stability_model_summary.tsv')}
    path=out/'Figure_3_Heldout_Classification.pdf'
    c=canvas.Canvas(str(path),pagesize=(610,760))
    for j,metric in enumerate(['accuracy','macro_F1']):
        left=121+j*303;bottom=454;width=165;height=230;vmin=.68;vmax=1
        text(c,24+j*303,720,'ab'[j],12)
        text(c,left+width/2,720,['Accuracy','Macro F1'][j],12,True)
        for tick in [.7,.8,.9,1.]:
            xx=left+(tick-vmin)/(vmax-vmin)*width
            line(c,xx,bottom,xx,bottom+height,'#DCE1E5')
            text(c,xx,bottom-16,f'{tick:.1f}',8,True)
        for i,(d,label) in enumerate(zip(DATASETS,LABELS)):
            yy=bottom+height-14-i*40
            text(c,left-114,yy-3,label,8)
            for model,color,offset in [('logistic','#0072B2',3),('xgboost','#D55E00',-3)]:
                r=lookup[d,model,metric]
                transform=lambda v:left+(float(v)-vmin)/(vmax-vmin)*width
                lo,hi,point=map(transform,[r['CI95_lower'],r['CI95_upper'],r['estimate']])
                line(c,lo,yy+offset,hi,yy+offset,color,1.4)
                for xx in [lo,hi]:line(c,xx,yy+offset-2,xx,yy+offset+2,color,1.2)
                c.setFillColor(HexColor(color));c.circle(point,yy+offset,2.3,stroke=0,fill=1)
    for xx,label,col in [(170,'Logistic regression','#0072B2'),(350,'XGBoost','#D55E00')]:
        c.setFillColor(HexColor(col));c.circle(xx,423,2.3,stroke=0,fill=1)
        text(c,xx+8,420,label,9)
    for j,model in enumerate(['logistic','xgboost']):
        x=72+j*303;y=210;cell=35
        text(c,24+j*303,392,'cd'[j],12)
        text(c,x+cell*2.5,392,['Logistic regression','XGBoost'][j],11,True)
        pred=read(h/'predictions'/f'combined_flank1Mb_{model}.tsv')
        matrix=[[sum(r['true_superpopulation']==a and r['predicted_superpopulation']==b
                     for r in pred) for b in CLASSES] for a in CLASSES]
        for a in range(5):
            for b in range(5):
                fraction=matrix[a][b]/sum(matrix[a]);yy=y+(4-a)*cell;xx=x+b*cell
                c.setFillColor(Color(1-.86*fraction,1-.65*fraction,1-.38*fraction))
                c.rect(xx,yy,cell,cell,stroke=0,fill=1)
                c.setFillColor(white if fraction>.6 else INK)
                c.setFont('Helvetica',9);c.drawCentredString(xx+cell/2,yy+21,str(matrix[a][b]))
                c.setFont('Helvetica',7);c.drawCentredString(xx+cell/2,yy+9,f'{100*fraction:.1f}%')
            text(c,x-29,y+(4-a)*cell+15,CLASSES[a],8)
            text(c,x+a*cell+cell/2,y-14,CLASSES[a],8,True)
        text(c,x+cell*2.5,y-32,'Predicted population',9,True)
        c.saveState();c.translate(x-46,y+cell*2.5);c.rotate(90)
        text(c,0,0,'True population',9,True);c.restoreState()
    text(c,305,160,'Combined extended-region confusion matrices; n = 501',9,True)
    text(c,24,132,'e',12)
    text(c,305,132,'Genomic interval comparison: combined XGBoost models',11,True)
    line(c,50,115,570,115)
    for x,label in [(50,'Predictor inventory'),(335,'Held-out accuracy'),(490,'Ranking overlap*')]:
        text(c,x,100,label,9,center=x>50,bold=True)
    line(c,50,93,570,93)
    for d,label,yy in [('combined_gene','Gene boundaries (877 variants)',77),
                       ('combined_flank1Mb','Gene + 1 Mb flanks (20,943 variants)',56)]:
        text(c,50,yy,label,9)
        text(c,335,yy,f"{100*float(lookup[d,'xgboost','accuracy']['estimate']):.2f}%",10,True,True)
        text(c,490,yy,f"{float(stable[d]['mean_pairwise_top50_Jaccard']):.4f}",10,True,True)
    text(c,305,35,'Higher accuracy coexisted with less reproducible variant rankings',9,True,True)
    text(c,305,19,'*Mean pairwise top-50 Jaccard overlap across five training-validation folds.',7,True)
    text(c,305,8,'Descriptive comparison; interval expansion was not isolated as a causal effect.',7,True)
    finish(c,path)

def plot_stability(out):
    summary={r['dataset']:r for r in read(DATA/'analysis/ML/SHAP_stability/stability_model_summary.tsv')}
    path=out/'Supplementary_Figure_S3_SHAP_Stability.pdf'
    c=canvas.Canvas(str(path),pagesize=(680,340))
    for j in range(2):
        left=120+j*340;width=195;bottom=45;height=230
        text(c,20+j*340,310,'ab'[j],12)
        text(c,left+width/2,310,['Top-50 Jaccard overlap','Variants in all five top-50 lists'][j],11,True)
        maximum=1 if j==0 else 40
        for tick in range(5):
            xx=left+width*tick/4;line(c,xx,bottom,xx,bottom+height,'#DCE1E5')
            text(c,xx,bottom-15,f'{maximum*tick/4:g}',8,True)
        for i,(d,label) in enumerate(zip(DATASETS,LABELS)):
            yy=bottom+height-14-i*40;r=summary[d];text(c,left-114,yy-3,label,8)
            if j==0:
                lo=float(r['minimum_pairwise_top50_Jaccard']);hi=float(r['maximum_pairwise_top50_Jaccard'])
                mean=float(r['mean_pairwise_top50_Jaccard'])
                line(c,left+lo*width,yy,left+hi*width,yy,'#0072B2',2)
                c.setFillColor(HexColor('#0072B2'));c.circle(left+mean*width,yy,3,stroke=0,fill=1)
            else:
                n=int(r['variants_in_top50_all_five_folds'])
                c.setFillColor(HexColor('#0072B2'));c.rect(left,yy-5,width*n/40,10,stroke=0,fill=1)
                text(c,left+width*n/40+4,yy-3,str(n),9)
    text(c,340,10,'Panel a: point = mean; line = observed range across ten fold pairs (not a confidence interval).',7,True)
    finish(c,path)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=ROOT/'generated/figures')
    args=parser.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    plot_pca(args.out);plot_performance(args.out);plot_stability(args.out)

if __name__=='__main__':main()
