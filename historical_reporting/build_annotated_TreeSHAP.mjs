import fs from 'node:fs/promises';
import {createRequire} from 'node:module';
import {pathToFileURL} from 'node:url';
const require=createRequire('C:/Users/parth/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/package.json');
const {Workbook,SpreadsheetFile}=await import(pathToFileURL(require.resolve('@oai/artifact-tool')).href);
const out='outputs/BRCA_TreeSHAP_annotated';
const specs=JSON.parse(await fs.readFile(out+'/workbook_data.json','utf8'));
const wb=Workbook.create();
const col=n=>{let s='';for(n++;n>0;n=Math.floor((n-1)/26))s=String.fromCharCode(65+(n-1)%26)+s;return s;};
for(const spec of specs){
 const s=wb.worksheets.add(spec.name),last=col(spec.headers.length-1),end=5+spec.rows.length;
 s.showGridLines=false;
 console.log(`Building ${spec.name}: ${spec.rows.length} rows`);
 s.getRange(`A1:${last}5`).format.font={name:'Arial',size:11,color:'#172A3A'};
 s.getRange('A2').values=[[spec.name==='Top 50 per model'?'Annotated XGBoost TreeSHAP rankings':spec.name]];
 s.getRange('A2').format.font={size:16,bold:true};
 s.getRange('A3').values=[['501 held-out individuals; raw class-margin contributions; descriptive rankings; training-fold stability pending.']];
 s.getRange(`A5:${last}${end}`).values=[spec.headers.map(h=>h.replaceAll('_',' ')),...spec.rows];
 s.getRange(`A5:${last}5`).format={fill:'#234766',font:{name:'Arial',size:11,bold:true,color:'#FFFFFF'},wrapText:true,rowHeight:90,verticalAlignment:'center'};
 s.getRange(`A6:A${end}`).format.rowHeight=27;
 for(let j=0;j<spec.headers.length;j++){
  const c=col(j),h=spec.headers[j],numeric=spec.rows.some(r=>typeof r[j]==='number');
  s.getRange(`${c}1:${c}5`).format.columnWidthPx=h==='variant_ID'||h==='leading_variant'?340:h==='dataset'?230:h.includes('gene_symbols')||h.includes('consequence_terms')||h.includes('eGene_names')||h==='cCRE_IDs'?370:h==='REF'||h==='ALT'?180:h.includes('SHAP')||h.endsWith('_rank')?200:180;
  const continuous=h.includes('SHAP')||h.startsWith('gnomAD_AF')||h==='maximum_additivity_error';
  if(continuous)s.getRange(`${c}6:${c}${end}`).setNumberFormat('0.000000E+00');
 }
 s.freezePanes.freezeRows(5);s.freezePanes.freezeColumns(spec.name==='Top 50 per model'?3:4);
 s.tables.add(`A5:${last}${end}`,true,spec.name.replaceAll(' ','')+'Table');
 if(spec.name==='Verification summary'){
  const notes=[
   'Global mean absolute SHAP averages absolute contributions over 501 held-out individuals and five classes. The bias term is excluded. Contributions explain raw class margins, not probabilities.',
   'Top 50 per model contains up to 50 variants with nonzero contributions. It is a presentation shortlist, not a significance threshold, evidence score or final prioritisation.',
   'Complete inventory preserves all 20,943 annotation variants and six model-specific ranks and global scores. Blank ranks mean outside that model scope; numerical zero means zero model contribution.',
   'Annotations were joined by exact variant ID with independent chromosome, position, REF and ALT checks. Clinical labels, regulatory overlaps and frequency context do not establish disease association.',
   'Class-specific mean absolute and signed contributions appear in the top-50 records. Complete individual contributions and full class-specific rankings remain in the saved analysis files.',
   'Correlated variants may share or exchange attribution. These results explain XGBoost; they do not explain logistic regression or establish that XGBoost is the better classifier. Training-fold ranking stability remains pending.',
   'Sources: six frozen TreeSHAP ranking files, 96 saved contribution batches and Integrated_variant_inventory.tsv. Source fingerprints and join policy are recorded with the analysis.'
  ];
  for(let k=0;k<notes.length;k++){const r=end+3+k;s.getRange(`A${r}:F${r}`).merge();s.getRange(`A${r}`).values=[[notes[k]]];s.getRange(`A${r}:F${r}`).format={wrapText:true,rowHeight:65,font:{name:'Arial',size:11,color:'#172A3A'}};}
 }
}
wb.recalculate();await fs.mkdir(out+'/previews',{recursive:true});
for(const spec of specs){
 const b=await wb.render({sheetName:spec.name,range:'A1:H11',scale:1,format:'png'});
 await fs.writeFile(out+'/previews/'+spec.name.replaceAll(' ','_')+'.png',new Uint8Array(await b.arrayBuffer()));
}
const b=await wb.render({sheetName:'Verification summary',range:'A13:F22',scale:1,format:'png'});
await fs.writeFile(out+'/previews/Notes.png',new Uint8Array(await b.arrayBuffer()));
console.log((await wb.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#NUM!',options:{useRegex:true,maxResults:20},summary:'Error scan'})).ndjson);
await (await SpreadsheetFile.exportXlsx(wb)).save(out+'/BRCA_Annotated_TreeSHAP.xlsx');
console.log('Export complete');
