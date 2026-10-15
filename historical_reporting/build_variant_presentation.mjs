import fs from 'node:fs/promises';
import {createRequire} from 'node:module';
import {pathToFileURL} from 'node:url';
const require=createRequire('C:/Users/parth/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/package.json');
const {Workbook,SpreadsheetFile}=await import(pathToFileURL(require.resolve('@oai/artifact-tool')).href);
const out='outputs/BRCA_variant_presentation';const specs=JSON.parse(await fs.readFile(out+'/workbook_data.json','utf8'));
const wb=Workbook.create();
const col=n=>{let s='';for(n++;n>0;n=Math.floor((n-1)/26))s=String.fromCharCode(65+(n-1)%26)+s;return s;};
for(const spec of specs){
 const s=wb.worksheets.add(spec.name),last=col(spec.headers.length-1),end=5+spec.rows.length;
 s.showGridLines=false;s.getRange(`A1:${last}${end}`).format.font={name:'Arial',size:11,color:'#172A3A'};
 s.getRange('A2').values=[[spec.name==='Main variant table'?'Representative population-informative BRCA-region variants':spec.name]];
 s.getRange('A2').format.font={size:16,bold:true};
 s.getRange('A3').values=[['Balanced training-derived presentation; five variants per gene and scope; annotations are contextual evidence.']];
 s.getRange(`A5:${last}${end}`).values=[spec.headers.map(h=>h.replaceAll('_',' ')),...spec.rows];
 s.getRange(`A5:${last}5`).format={fill:'#234766',font:{name:'Arial',size:11,bold:true,color:'#FFFFFF'},wrapText:true,rowHeight:85,verticalAlignment:'center'};
 s.getRange(`A6:A${end}`).format.rowHeight=spec.name==='Main variant table'?60:28;
 for(let j=0;j<spec.headers.length;j++){
  const c=col(j),h=spec.headers[j];
  const widths={gene:100,scope:230,variant_GRCh38:650,top50_training_folds:150,mean_fold_absolute_SHAP:180,
    maximum_AF_difference:170,VEP_highest_impact:170,cCRE_classes:230,GTEx_target_context:300,ClinVar_CLNSIG:320};
  s.getRange(`${c}1:${c}5`).format.columnWidthPx=widths[h]??(h==='variant_ID'?650:h==='dataset'?240:h==='REF'||h==='ALT'?450:230);
  const continuous=(h.includes('SHAP')&&!h.endsWith('_rank')&&h!=='folds_with_nonzero_SHAP')||h.startsWith('gnomAD_AF');
  if(continuous)s.getRange(`${c}6:${c}${end}`).setNumberFormat('0.000000E+00');
  if(h==='maximum_AF_difference'||h==='maximum_superpopulation_AF_difference'||h.startsWith('ALT_AF_'))s.getRange(`${c}6:${c}${end}`).setNumberFormat('0.0000');
  if(spec.name==='Main variant table')s.getRange(`${c}6:${c}${end}`).format.wrapText=true;
 }
 s.freezePanes.freezeRows(5);s.freezePanes.freezeColumns(2);s.tables.add(`A5:${last}${end}`,true,spec.name.replaceAll(' ','')+'Table');
 if(spec.name==='Main variant table'){
  const notes=[
   'Presentation rule: five variants per gene from the combined gene-boundary model and five per gene outside the gene boundaries from the combined gene-plus-1-Mb model. This is a balanced representative list, not a global top-20 ranking.',
   'Within each gene/scope stratum, order by training-fold top-50 recurrence, then mean fold mean absolute SHAP; exact ties use variant ID. Held-out rankings and performance do not select variants.',
   'All 529 model-variant candidates appearing in at least one training-fold top-50 list are retained with complete evidence on Candidate evidence. A variant can appear in several model-specific lists.',
   'Maximum AF difference is the largest minus smallest alternate-allele frequency across five super-populations in the 2,503-participant cohort. SHAP values explain XGBoost population classification, not cancer risk.',
   'VEP impact is predicted consequence, not clinical pathogenicity. cCRE overlap and GTEx eQTL matches do not demonstrate regulation of BRCA1/BRCA2. GTEx target context distinguishes BRCA-expression matches from other eGenes.',
   'ClinVar labels are retained as recorded. No exact match is not benign. Exact phased SNP-block marker membership is provided in Candidate evidence; absence is not a demonstration of absence of LD.',
   'Selection quotas and recurrence are descriptive, not significance thresholds. Fitting folds overlap. Correlated variants can exchange attribution. No composite biological evidence score is assigned.',
   'Sources: verified training-fold stability candidates; original five-super-population frequency comparison tables; phased SNP block marker definitions; integrated VEP, ClinVar, ENCODE, GTEx and gnomAD annotation inventory.'
  ];
  for(let k=0;k<notes.length;k++){const r=end+3+k;s.getRange(`A${r}:F${r}`).merge();s.getRange(`A${r}`).values=[[notes[k]]];s.getRange(`A${r}:F${r}`).format={wrapText:true,rowHeight:65,font:{name:'Arial',size:11,color:'#172A3A'}};}
 }
}
wb.recalculate();await fs.mkdir(out+'/previews',{recursive:true});
for(const spec of specs){const b=await wb.render({sheetName:spec.name,range:spec.name==='Main variant table'?'A1:J12':'A1:H11',scale:1,format:'png'});await fs.writeFile(out+'/previews/'+spec.name.replaceAll(' ','_')+'.png',new Uint8Array(await b.arrayBuffer()));}
const b=await wb.render({sheetName:'Main variant table',range:'A28:F37',scale:1,format:'png'});await fs.writeFile(out+'/previews/Notes.png',new Uint8Array(await b.arrayBuffer()));
console.log((await wb.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#NUM!',options:{useRegex:true,maxResults:20},summary:'Error scan'})).ndjson);
await (await SpreadsheetFile.exportXlsx(wb)).save(out+'/BRCA_Variant_Presentation_Tables.xlsx');console.log('Export complete');
