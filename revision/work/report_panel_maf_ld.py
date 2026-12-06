"""Verify A1 reporting tables and create a vector distribution figure."""
from collections import defaultdict
import csv
import json
from pathlib import Path
import numpy as np
from reportlab.graphics.shapes import Drawing,String,Line
from reportlab.graphics.charts.lineplots import LinePlot
from reportlab.graphics import renderPDF,renderSVG
from reportlab.lib import colors
import pypdfium2 as pdfium
from brca_matched_markers import rows,sha,require,write_tsv,put_json

ROOT=Path(__file__).resolve().parents[1]/'outputs/Matched_Markers_2026_12_03_v2/repeated_controlled/models_and_rankings/maf_ld_distributions'


def main():
    complete=json.loads((ROOT/'COMPLETE.json').read_text())
    require(complete['panels']==450 and complete['allocations']==10 and complete['inner_pairs_above_threshold']==0,'Completion checks')
    for name,digest in complete['outputs_sha256'].items():require(sha(ROOT/name)==digest,'Reporting output changed')
    require(complete['policy_sha256']==sha(ROOT/'policy.json'),'Distribution policy changed')
    maf=rows(ROOT/'panel_MAF_summary.tsv');ld=rows(ROOT/'panel_LD_summary.tsv')
    require(len(maf)==1350 and len({(r['panel_id'],r['scope']) for r in maf})==1350,'MAF reporting coverage')
    require(len(ld)==12150,'LD reporting coverage')
    for r in maf+ld:
        if int(r['n_valid']):
            q=[float(r[k]) for k in ['minimum','q05','q25','median','q75','q95','maximum']]
            require(all(a<=b+1e-12 for a,b in zip(q,q[1:])),'Quantile ordering')
            require(q[0]-1e-12<=float(r['mean'])<=q[-1]+1e-12,'Mean outside bounds')
    for name,keys in [('panel_MAF_histograms.tsv',['panel_id','scope']),('panel_LD_histograms.tsv',['panel_id','scope','window'])]:
        hist=defaultdict(list)
        for r in rows(ROOT/name):hist[tuple(r[k] for k in keys)].append(r)
        for rs in hist.values():
            proportions=[float(r['proportion']) for r in rs if r['proportion']!='']
            if proportions:require(abs(sum(proportions)-1)<1e-12,'Histogram mass')
    curves=rows(ROOT/'ECDF_summary.tsv');groups=defaultdict(list)
    for r in curves:groups[r['regime'],r['inventory'],r['scope'],r['measure']].append(r)
    for rs in groups.values():
        defined=[r for r in sorted(rs,key=lambda r:float(r['grid'])) if r['proportion_mean']!='']
        values=[float(r['proportion_mean']) for r in defined]
        if values:require(all(a<=b+1e-12 for a,b in zip(values,values[1:])) and abs(values[-1]-1)<1e-12,'ECDF monotonicity/endpoint')
    maf_summary={(r['regime'],r['inventory']):r for r in rows(ROOT/'MAF_distribution_summary.tsv') if r['scope']=='combined'}
    ld_summary={(r['regime'],r['inventory']):r for r in rows(ROOT/'LD_distribution_summary.tsv') if r['scope']=='combined' and r['window']=='within_500kb'}
    summary=[]
    for regime in ['unpruned_large','unpruned_small','LD_small']:
        for inventory in ['gene','extended','flank_only']:
            m=maf_summary[regime,inventory];l=ld_summary[regime,inventory]
            summary.append(dict(regime=regime,inventory=inventory,features=801 if regime=='unpruned_large' else 58,
                mean_training_MAF=float(m['mean_mean']),mean_panel_MAF_median=float(m['median_mean']),
                mean_training_r2_within500kb=float(l['mean_mean']),mean_panel_r2_median=float(l['median_mean']),
                mean_fraction_r2_ge_0_2=float(l['fraction_r2_ge_0_2_mean']),
                mean_eligible_LD_pairs=float(l['n_valid_mean'])))
    write_tsv(ROOT/'combined_panel_overview.tsv',summary)
    # Standard ReportLab line charts: vector output plus a rendered preview.
    drawing=Drawing(720,850)
    drawing.add(String(40,818,'Matched-panel allele-frequency and LD distributions',fontName='Helvetica-Bold',fontSize=16))
    palette=[colors.HexColor('#0072B2'),colors.HexColor('#D55E00'),colors.HexColor('#009E73')]
    inventories=['gene','extended','flank_only'];labels=['Gene boundaries','Extended regions','Flank-only']
    for j,(label,color) in enumerate(zip(labels,palette)):
        x=45+j*215;drawing.add(Line(x,790,x+24,790,strokeColor=color,strokeWidth=2))
        drawing.add(String(x+30,786,label,fontName='Helvetica',fontSize=10))
    regimes=[('unpruned_large','Unpruned: 801 variants'),('unpruned_small','Unpruned: 58 variants'),('LD_small','LD-pruned: 58 variants')]
    for row,(regime,title) in enumerate(regimes):
        for col,measure in enumerate(['MAF','LD_r2']):
            x=50+350*col;y=580-235*row
            drawing.add(String(x-20,y+160,'abcdef'[2*row+col],fontName='Helvetica-Bold',fontSize=12))
            drawing.add(String(x,y+160,title,fontName='Helvetica-Bold',fontSize=11))
            drawing.add(String(x,y+144,'Cumulative proportion',fontName='Helvetica',fontSize=9))
            plot=LinePlot();plot.x=x;plot.y=y;plot.width=260;plot.height=130
            plot.data=[]
            for inventory in inventories:
                rs=sorted(groups[regime,inventory,'combined',measure],key=lambda r:float(r['grid']))
                plot.data.append([(float(r['grid']),float(r['proportion_mean'])) for r in rs])
            plot.xValueAxis.valueMin=0;plot.xValueAxis.valueMax=.5 if measure=='MAF' else 1
            plot.xValueAxis.valueStep=.1 if measure=='MAF' else .2
            plot.xValueAxis.labelTextFormat='%.1f';plot.xValueAxis.labels.fontSize=8
            plot.yValueAxis.valueMin=0;plot.yValueAxis.valueMax=1;plot.yValueAxis.valueStep=.2
            plot.yValueAxis.labelTextFormat='%.1f';plot.yValueAxis.labels.fontSize=8
            plot.lines.strokeWidth=1.8
            for i,color in enumerate(palette):plot.lines[i].strokeColor=color
            plot.xValueAxis.strokeColor=colors.HexColor('#555555');plot.yValueAxis.strokeColor=colors.HexColor('#555555')
            drawing.add(plot)
            drawing.add(String(x+130,y-30,'Minor allele frequency' if measure=='MAF' else 'Genotype LD (r-squared)',
                textAnchor='middle',fontName='Helvetica',fontSize=10))
    caption=[
        'Training participants only. Curves average five panel ECDFs within each allocation, then ten allocations.',
        'LD includes unique same-locus pairs at distances 0-500 kb; cross-chromosome pairs are excluded.',
        'Marker spacing and MAF distributions differ between inventories; count matching does not match these properties.',
        'Full distance-band, locus-specific, histogram and quantile results are supplied in the accompanying tables.'
    ]
    for i,line in enumerate(caption):drawing.add(String(40,53-12*i,line,fontName='Helvetica',fontSize=8.5))
    pdf=ROOT/'A1_MAF_LD_distributions.pdf';svg=ROOT/'A1_MAF_LD_distributions.svg'
    renderPDF.drawToFile(drawing,str(pdf));renderSVG.drawToFile(drawing,str(svg))
    document=pdfium.PdfDocument(str(pdf));require(len(document)==1,'Figure page count')
    page=document[0];bitmap=page.render(scale=1.7);bitmap.to_pil().save(ROOT/'A1_MAF_LD_distributions.png')
    notes='''A1 distribution reporting: completed

All 450 frozen panels from the final ten-allocation controlled analysis were
summarised without changing variants, allocations, models or predictions.
MAF was calculated among called diploid genotypes in each outer training set.
LD was squared ALT-dosage Pearson correlation, with pairwise-complete calls
if missing; no imputation was used for these descriptive LD calculations.
Cross-chromosome pairs were excluded. Primary LD summaries use distances
0-500 kb inclusive; seven distance bands and all same-locus pairs are supplied.
Zero-distance allele-defined variant pairs are included and counted explicitly.

MAF and LD histograms, quantiles and ECDFs are supplied for both loci combined
and separately. Panel distributions were averaged within allocation before
averaging across allocations; allocation SDs describe variation, not confidence
intervals based on independent markers, pairs, panels or cohorts.

All panel MAFs matched saved fitting-eligibility statistics. One thousand
deterministic high-LD pair checks agreed with PLINK within 0.000000500.
For the LD-pruned panels, 1,500 locus-by-panel-by-fitting-fold diagnostics
found no within500kb pair above r2=.2 plus numerical tolerance2e-5.

The important qualification is that MAF remains unmatched. For example, in
801-variant panels mean MAFs were .1838 gene, .1379 extended and .1364 flank.
After pruning/count matching at58, the corresponding means were .0450,
.0629 and .0663. Pruning therefore changes the allele-frequency spectrum
as well as correlation structure. Do not attribute performance changes solely
to LD, or describe the panels as MAF-matched or biologically independent.

Mean within500kb r2 for801-variant panels was .1773 gene, .0319 extended and
.0290 flank; after pruning/count matching at58 it was .00415, .00304 and
.00307. These pooled comparisons also reflect different physical spacing.
Distance-band summaries allow the spatial component to be examined explicitly.

Suggested Methods addition:
Training-set MAF and genotype LD distributions were summarised for each sampled
panel using histograms, quantiles and empirical cumulative distributions. LD
summaries included same-locus variant pairs within500kb and prespecified distance
bands. Panel summaries were averaged within allocation before summarising
allocation variability. Undefined LD pairs were excluded and counted separately.

Suggested Results addition:
Count-matched inventories retained different allele-frequency and LD profiles.
LD pruning reduced pairwise correlations but also altered the MAF distribution,
so the controlled comparisons did not isolate an effect of LD independent of
marker composition and allele frequency. Full distributions are provided in
the supplementary reporting tables.

This completes the previously outstanding MAF/LD-distribution reporting for
the final repeated controlled A1 comparison. The manuscript and existing
supplementary workbook files have not yet been edited.
'''
    (ROOT/'A1_reporting_notes.txt').write_text(notes)
    put_json(ROOT/'REPORT_VERIFICATION.json',dict(source_complete_sha256=sha(ROOT/'COMPLETE.json'),
        histograms_and_ECDFs_verified=True,panel_MAF_rows=len(maf),panel_LD_rows=len(ld),figure_pages=1,
        outputs_sha256={name:sha(ROOT/name) for name in ['combined_panel_overview.tsv','A1_MAF_LD_distributions.pdf',
            'A1_MAF_LD_distributions.svg','A1_MAF_LD_distributions.png','A1_reporting_notes.txt']}))
    print('PASS: histogram mass, quantile ordering, ECDF monotonicity and source hashes verified.')
    print('A1 reporting tables, vector figure and manuscript notes saved.')


if __name__=='__main__':main()
