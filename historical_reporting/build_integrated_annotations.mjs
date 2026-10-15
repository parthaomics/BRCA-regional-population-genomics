import fs from 'node:fs/promises';
import {createRequire} from 'node:module';
import {pathToFileURL} from 'node:url';
const require=createRequire('C:/Users/parth/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/package.json');
const {Workbook,SpreadsheetFile}=await import(pathToFileURL(require.resolve('@oai/artifact-tool')).href);
const out='outputs/BRCA_integrated_annotations';
const specs=JSON.parse(await fs.readFile('outputs/BRCA_integrated_checks/workbook_data.json','utf8'));
const wb=Workbook.create();
const col=n=>{let s='';for(n++;n;n=Math.floor((n-1)/26))s=String.fromCharCode(65+(n-1)%26)+s;return s;};
const notes={
 'Annotation summary':'Summary of functional, clinical, regulatory and external-frequency annotations for GRCh38 BRCA1/BRCA2 gene-boundary and gene-plus-1-Mb datasets. Counts are unique variants. Gene-boundary counts are included in extended-region counts; evidence columns overlap. VEP HIGH denotes predicted impact, not clinical pathogenicity. GTEx matches may target other genes; cCRE overlap is candidate context, not functional validation.',
 'Integrated inventory':'One row per study variant. Source annotation records remain authoritative for individual transcripts, ClinVar classifications/review/conditions and GTEx associations. List-valued columns are unions, not one-to-one record relationships. Missing gnomAD values are blank, not zero; FILTER labels distinguish PASS from flagged matches. No score or ranking applied.'};
for(const spec of specs){
 const s=wb.worksheets.add(spec.name),last=col(spec.headers.length-1),end=5+spec.rows.length;
 s.showGridLines=false;s.getRange(`A1:${last}${end}`).format.font={name:'Arial',size:11,color:'#172A3A'};
 s.getRange('A2').values=[[spec.name]];s.getRange('A2').format.font={size:16,bold:true};
 s.getRange('A3:H3').merge();s.getRange('A3').values=[[notes[spec.name]]];s.getRange('A3:H3').format={wrapText:true,rowHeight:90};
 s.getRange(`A5:${last}${end}`).values=[spec.headers.map(h=>h.replaceAll('_',' ')),...spec.rows];
 s.getRange(`A5:${last}5`).format={fill:'#234766',font:{name:'Arial',size:11,bold:true,color:'#FFFFFF'},wrapText:true,rowHeight:80};
 for(let j=0;j<spec.headers.length;j++){
  const c=col(j),h=spec.headers[j];const longest=spec.rows.reduce((m,r)=>typeof r[j]==='string'?Math.max(m,r[j].length):m,0);
  const lists=h.includes('terms')||h.includes('symbols')||h.includes('names')||h.endsWith('IDs')||h==='GTEx_tissues';
  s.getRange(`${c}1:${c}${end}`).format.columnWidthPx=lists?Math.min(900,Math.max(260,longest*7+25)):Math.max(200,longest*7+25);
  s.getRange(`${c}6:${c}${end}`).setNumberFormat(h.startsWith('gnomAD_AF')?'0.00000E+00':h==='gnomAD_AN'||typeof spec.rows[0][j]==='number'?'#,##0':'@');
 }
 s.getRange(`A6:${last}${end}`).format.rowHeight=25;s.freezePanes.freezeRows(5);s.freezePanes.freezeColumns(spec.name==='Integrated inventory'?4:2);
}
const read=wb.worksheets.add('Read me');
const info=[['Purpose','Compact manuscript annotation summary plus the complete 20,943-variant integrated inventory. Summary table numbering remains unassigned. Detailed evidence remains in the existing supporting Excel workbooks and source records.'],['Input','GRCh38: BRCA1 gene 579 variants, extended region 9,954; BRCA2 gene 298 variants, extended region 10,989. Cohort 2,503; pooled MAF >=1%.'],['VEP','VEP 116.2; Ensembl release 116 GRCh38 cache, GENCODE 50. Highest impact across retained features; HIGH is not a pathogenicity classification. Gene symbols may refer to neighbouring genes.'],['ClinVar','Independent normalised exact matching, GRCh38 snapshot dated 4 October 2026. Aggregate labels are preserved as unions; source records retain the association between classification, review status and condition. Empty CLNSIG is not benign.'],['ENCODE','SCREEN Registry V4. Primary overlap uses changed reference bases; insertion breakpoints must lie strictly inside a cCRE. Boundary contacts are separate. No BRCA target or regulatory effect is inferred from overlap.'],['GTEx','GTEx v8 significant files for six tissues; normalised exact allele matching. GENCODE v26 exact versioned gene-name mapping. BRCA1-expression matches: none; BRCA2-expression matches: ten variants in breast mammary tissue. This does not establish absence of BRCA1 regulation.'],['gnomAD','gnomAD v4.1 genomes. Source FILTER labels and global/selected ancestry frequencies retained. nfe denotes non-Finnish European, not the complete 1000 Genomes EUR group. PASS matches provide primary external frequency context; no formal replication claim.'],['Counting','Counts across annotation sources overlap and must not be summed as distinct variants. Gene-boundary rows are subsets of extended-region rows. Inventory list columns do not imply that every listed annotation shares the same transcript, condition or tissue.'],['Missing values','Blank numeric gnomAD cells denote missing values. Unmatched records are not assigned AF=0. An absent annotation is not evidence of benignity or absence of regulation.'],['Analysis status','Annotation integration complete. No evidence score, variant ranking, clinical classification or disease association inferred. Source status IDs and all original variant identities reconciled.'],['Source inventory','C:/BRCA_October26/analysis/annotation/integrated/Integrated_variant_inventory.tsv'],['Source summary','C:/BRCA_October26/analysis/annotation/integrated/Annotation_scope_summary.tsv'],['Source provenance','C:/BRCA_October26/analysis/annotation/integrated/integration_source_SHA256.txt ; source records in VEP_summary, ClinVar, ENCODE, GTEx and gnomAD annotation folders.']];
read.getRange('A1:B17').format.font={name:'Arial',size:11};read.getRange('A1:A17').format.columnWidthPx=220;read.getRange('B1:B17').format.columnWidthPx=1050;
read.getRange('A2').values=[['Integrated annotations: verified summary']];read.getRange('A2').format.font={size:16,bold:true};read.getRange('A5:B17').values=info;read.getRange('A5:B17').format={wrapText:true,rowHeight:75};read.getRange('A5:A17').format.font={bold:true};
wb.recalculate();await fs.mkdir(out+'/previews',{recursive:true});
for(const name of [...specs.map(s=>s.name),'Read me']){const blob=await wb.render({sheetName:name,range:name==='Read me'?'A1:B17':'A1:H10',scale:1,format:'png'});await fs.writeFile(out+'/previews/'+name.replaceAll(' ','_')+'.png',new Uint8Array(await blob.arrayBuffer()));}
await (await SpreadsheetFile.exportXlsx(wb)).save(out+'/BRCA_Integrated_Annotations.xlsx');console.log('Exported integrated annotation workbook.');
