import fs from 'node:fs/promises';
import {createRequire} from 'node:module';
import {pathToFileURL} from 'node:url';
const require=createRequire('C:/Users/parth/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/package.json');
const {Workbook,SpreadsheetFile}=await import(pathToFileURL(require.resolve('@oai/artifact-tool')).href);
const out='outputs/BRCA_ML_CV_report';
const specs=JSON.parse(await fs.readFile(out+'/workbook_data.json','utf8'));
const wb=Workbook.create();const col=n=>String.fromCharCode(65+n);
for(const spec of specs){
 const s=wb.worksheets.add(spec.name),last=col(spec.headers.length-1),end=5+spec.rows.length;
 s.showGridLines=false;
 s.getRange(`A1:${last}${end}`).format.font={name:'Arial',size:11,color:'#172A3A'};
 s.getRange('A2').values=[[spec.name==='Selected settings'?'BRCA training-only model selection':spec.name]];
 s.getRange('A2').format.font={size:16,bold:true};
 s.getRange('A3').values=[['Five fixed family-aware folds; 2,002 training participants; held-out test performance not included.']];
 s.getRange(`A5:${last}${end}`).values=[spec.headers.map(h=>h.replaceAll('_',' ')),...spec.rows];
 s.getRange(`A5:${last}5`).format={fill:'#234766',font:{name:'Arial',size:11,bold:true,color:'#FFFFFF'},wrapText:true,rowHeight:65,verticalAlignment:'center'};
 s.getRange(`A6:${last}${end}`).format.rowHeight=25;
 for(let j=0;j<spec.headers.length;j++){
  const c=col(j),h=spec.headers[j];
  s.getRange(`${c}1:${c}${end}`).format.columnWidthPx=h==='dataset'?240:h==='configuration'?200:h==='model'?140:145;
  s.getRange(`${c}6:${c}${end}`).setNumberFormat(h.includes('mean_')||h.includes('SD_')||['accuracy','balanced_accuracy','macro_F1','weighted_F1'].includes(h)?'0.0000':h==='elapsed_seconds'?'0.00':typeof spec.rows[0][j]==='number'?'#,##0':'@');
 }
 s.freezePanes.freezeRows(5);s.tables.add(`A5:${last}${end}`,true,spec.name.replaceAll(' ','')+'Table');
 if(spec.name==='Selected settings'){
  const notes=[
   'Selection: highest mean validation macro F1 within each dataset and model; exact ties retain the first listed setting.',
   'SD is the sample standard deviation across five folds, not a confidence interval. Tuning CV is not independent final performance.',
   'Gene means gene boundaries. flank1Mb means the gene plus 1 Mb on each side. Separate-locus comparisons use the same participants and folds.',
   'Constant features are removed within fitting folds. Logistic scaling is fitted within each fold. The starting pooled MAF inventory used all 2,503 participants.',
   'Sources: CV_fold_scores.tsv, CV_configuration_summary.tsv, CV_selected_configurations.tsv and 120 saved fit checkpoints; provenance is recorded in CV_policy.json.',
   'Verification reconciles checkpoint metrics and independently recomputes fold means and SDs; individual predictions were not saved or regenerated.'
  ];
  for(let k=0;k<notes.length;k++){let r=end+3+k;s.getRange(`A${r}:H${r}`).merge();s.getRange(`A${r}`).values=[[notes[k]]];s.getRange(`A${r}:H${r}`).format={wrapText:true,rowHeight:48,font:{name:'Arial',size:11,color:'#172A3A'}};}
 }
}
wb.recalculate();await fs.mkdir(out+'/previews',{recursive:true});
for(const spec of specs){
 const b=await wb.render({sheetName:spec.name,range:`A1:${col(spec.headers.length-1)}12`,scale:1,format:'png'});
 await fs.writeFile(out+'/previews/'+spec.name.replaceAll(' ','_')+'.png',new Uint8Array(await b.arrayBuffer()));
}
const b=await wb.render({sheetName:'Selected settings',range:'A19:H27',scale:1,format:'png'});
await fs.writeFile(out+'/previews/Notes.png',new Uint8Array(await b.arrayBuffer()));
console.log((await wb.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#NUM!',options:{useRegex:true,maxResults:20},summary:'Error scan'})).ndjson);
await (await SpreadsheetFile.exportXlsx(wb)).save(out+'/BRCA_ML_Training_CV.xlsx');
console.log('Export complete');
