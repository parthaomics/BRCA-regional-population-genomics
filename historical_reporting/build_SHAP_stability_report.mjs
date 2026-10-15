import fs from 'node:fs/promises';
import {createRequire} from 'node:module';
import {pathToFileURL} from 'node:url';
const require=createRequire('C:/Users/parth/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/package.json');
const {Workbook,SpreadsheetFile}=await import(pathToFileURL(require.resolve('@oai/artifact-tool')).href);
const out='outputs/BRCA_SHAP_stability_report';
const specs=JSON.parse(await fs.readFile(out+'/workbook_data.json','utf8'));
const wb=Workbook.create();
const col=n=>{let s='';for(n++;n>0;n=Math.floor((n-1)/26))s=String.fromCharCode(65+(n-1)%26)+s;return s;};
for(const spec of specs){
 console.log(`Building ${spec.name}: ${spec.rows.length} rows`);
 const s=wb.worksheets.add(spec.name),last=col(spec.headers.length-1),end=5+spec.rows.length;
 s.showGridLines=false;
 s.getRange(`A1:${last}5`).format.font={name:'Arial',size:11,color:'#172A3A'};
 s.getRange('A2').values=[[spec.name==='Model stability'?'Training-fold TreeSHAP ranking stability':spec.name]];
 s.getRange('A2').format.font={size:16,bold:true};
 s.getRange('A3').values=[['Five family-aware training folds; 2,002 training participants; frozen XGBoost settings; held-out participants excluded.']];
 s.getRange(`A5:${last}${end}`).values=[spec.headers.map(h=>h.replaceAll('_',' ')),...spec.rows];
 s.getRange(`A5:${last}5`).format={fill:'#234766',font:{name:'Arial',size:11,bold:true,color:'#FFFFFF'},wrapText:true,rowHeight:100,verticalAlignment:'center'};
 s.getRange(`A6:A${end}`).format.rowHeight=27;
 for(let j=0;j<spec.headers.length;j++){
  const c=col(j),h=spec.headers[j];
  s.getRange(`${c}1:${c}5`).format.columnWidthPx=h==='variant_ID'?650:h==='dataset'?240:h==='REF'||h==='ALT'?450:h.includes('gene_symbols')||h.includes('consequence_terms')||h.includes('eGene_names')||h==='cCRE_IDs'?370:h.includes('SHAP')?230:h.includes('Jaccard')?220:190;
  const continuous=(h.includes('SHAP')&&!h.endsWith('_rank')&&h!=='folds_with_nonzero_SHAP')||h.startsWith('gnomAD_AF');
  if(continuous)s.getRange(`${c}6:${c}${end}`).setNumberFormat('0.000000E+00');
  if(h.includes('Jaccard'))s.getRange(`${c}6:${c}${end}`).setNumberFormat('0.0000');
 }
 s.freezePanes.freezeRows(5);if(spec.name!=='Model stability')s.freezePanes.freezeColumns(2);
 s.tables.add(`A5:${last}${end}`,true,spec.name.replaceAll(' ','')+'Table');
 if(spec.name==='Model stability'){
  const notes=[
   'Each of six frozen XGBoost settings was refitted in five fitting folds. TreeSHAP explained only the corresponding validation participants. All 30 refits reproduced the original CV metrics.',
   'Top-50 membership uses nonzero mean absolute SHAP across validation participants and five classes; bias excluded. Exact ties are ordered by variant ID.',
   'Jaccard = shared variants / union of variants in two top-50 lists. A value of 1 means identical lists and 0 means no shared variants. Ten fold pairs are summarised per model.',
   'Annotated candidates contains every variant appearing in a top-50 list in at least one fitting/validation fold. This is a descriptive candidate list, not a significance threshold or final prioritisation.',
   'All variant recurrence preserves all 43,640 model-specific variant records. Positive-SHAP rank is blank when contribution is zero; zero remains a numerical value in the contribution statistics.',
   'SD is the sample standard deviation of five fold-specific mean absolute SHAP values, not a confidence interval. Fitting folds overlap and parameter settings were previously selected by training CV; this is not nested independent validation.',
   'Correlated variants may exchange attribution. Recurrence does not establish independent causality, BRCA-specific regulation or clinical pathogenicity. The pooled MAF starting inventory used all 2,503 participants.',
   'Sources: saved fold-result archives, frozen CV settings, variant_ranking_stability.tsv, fold_top50_overlap.tsv and Integrated_variant_inventory.tsv. Source fingerprints are recorded with the analysis.'
  ];
  for(let k=0;k<notes.length;k++){const r=end+3+k;s.getRange(`A${r}:F${r}`).merge();s.getRange(`A${r}`).values=[[notes[k]]];s.getRange(`A${r}:F${r}`).format={wrapText:true,rowHeight:65,font:{name:'Arial',size:11,color:'#172A3A'}};}
 }
}
wb.recalculate();await fs.mkdir(out+'/previews',{recursive:true});
for(const spec of specs){
 const b=await wb.render({sheetName:spec.name,range:'A1:H11',scale:1,format:'png'});
 await fs.writeFile(out+'/previews/'+spec.name.replaceAll(' ','_')+'.png',new Uint8Array(await b.arrayBuffer()));
}
const b=await wb.render({sheetName:'Model stability',range:'A13:F23',scale:1,format:'png'});
await fs.writeFile(out+'/previews/Notes.png',new Uint8Array(await b.arrayBuffer()));
console.log((await wb.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#NUM!',options:{useRegex:true,maxResults:20},summary:'Error scan'})).ndjson);
await (await SpreadsheetFile.exportXlsx(wb)).save(out+'/BRCA_SHAP_Ranking_Stability.xlsx');
console.log('Export complete');
