import fs from 'node:fs/promises';
import {createRequire} from 'node:module';
import {pathToFileURL} from 'node:url';
const require=createRequire('C:/Users/parth/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/package.json');
const {Workbook,SpreadsheetFile}=await import(pathToFileURL(require.resolve('@oai/artifact-tool')).href);
const out='outputs/BRCA_ML_heldout_report';
const specs=JSON.parse(await fs.readFile(out+'/workbook_data.json','utf8'));
const wb=Workbook.create();const col=n=>String.fromCharCode(65+n);
for(const spec of specs){
 const s=wb.worksheets.add(spec.name),last=col(spec.headers.length-1),end=5+spec.rows.length;
 s.showGridLines=false;
 s.getRange(`A1:${last}${end}`).format.font={name:'Arial',size:11,color:'#172A3A'};
 s.getRange('A2').values=[[spec.name==='Performance'?'BRCA held-out classification performance':spec.name]];
 s.getRange('A2').format.font={size:16,bold:true};
 s.getRange('A3').values=[['501 held-out participants; 365 family groups; 2,002 training participants; frozen settings.']];
 s.getRange(`A5:${last}${end}`).values=[spec.headers.map(h=>h.replaceAll('_',' ')),...spec.rows];
 s.getRange(`A5:${last}5`).format={fill:'#234766',font:{name:'Arial',size:11,bold:true,color:'#FFFFFF'},wrapText:true,rowHeight:65,verticalAlignment:'center'};
 s.getRange(`A6:${last}${end}`).format.rowHeight=25;
 for(let j=0;j<spec.headers.length;j++){
  const c=col(j),h=spec.headers[j];
  s.getRange(`${c}1:${c}${end}`).format.columnWidthPx=h==='dataset'?240:h==='comparison'?235:h==='metric'?180:150;
  const integer=['candidate_features','bootstrap_replicates','test_samples','count'].includes(h);
  s.getRange(`${c}6:${c}${end}`).setNumberFormat(integer?'#,##0':typeof spec.rows[0][j]==='number'?'0.0000':'@');
 }
 s.freezePanes.freezeRows(5);s.tables.add(`A5:${last}${end}`,true,spec.name.replaceAll(' ','')+'Table');
 if(spec.name==='Performance'){
  const notes=[
   'Gene means gene boundaries; flank1Mb means gene plus 1 Mb on each side. Candidate features are before training-only constant-feature removal.',
   'Accuracy, balanced accuracy, macro F1 and weighted F1 are proportions on a 0–1 scale. Full intervals for all four metrics appear in Metric intervals.',
   '95% percentile intervals use 10,000 bootstrap replicates, seed 20261011. Resample family groups with replacement separately within each super-population.',
   'Use the same resampled groups for every model. Paired differences are logistic regression minus XGBoost; positive values favour logistic regression.',
   'Intervals are conditional on the fixed training data, models and holdout split. They do not quantify uncertainty from retraining or alternative splits. No hypothesis-test P values are reported.',
   'Confusion counts: rows identify true populations and columns identify predicted populations. All 12 models use the same 501 held-out participants.',
   'The starting pooled MAF inventory used all 2,503 participants. Model filtering and scaling used fitting participants only. Outcomes measure population classification, not cancer risk.',
   'Sources: frozen held-out prediction files, heldout_model_metrics.tsv, heldout_population_metrics.tsv and heldout_confusion_matrices.tsv. Source fingerprints and bootstrap policy are saved with the analysis.'
  ];
  for(let k=0;k<notes.length;k++){const r=end+3+k;s.getRange(`A${r}:H${r}`).merge();s.getRange(`A${r}`).values=[[notes[k]]];s.getRange(`A${r}:H${r}`).format={wrapText:true,rowHeight:55,font:{name:'Arial',size:11,color:'#172A3A'}};}
 }
}
wb.recalculate();await fs.mkdir(out+'/previews',{recursive:true});
for(const spec of specs){
 const b=await wb.render({sheetName:spec.name,range:`A1:${col(spec.headers.length-1)}12`,scale:1,format:'png'});
 await fs.writeFile(out+'/previews/'+spec.name.replaceAll(' ','_')+'.png',new Uint8Array(await b.arrayBuffer()));
}
const b=await wb.render({sheetName:'Performance',range:'A19:H28',scale:1,format:'png'});
await fs.writeFile(out+'/previews/Notes.png',new Uint8Array(await b.arrayBuffer()));
console.log((await wb.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#NUM!',options:{useRegex:true,maxResults:20},summary:'Error scan'})).ndjson);
await (await SpreadsheetFile.exportXlsx(wb)).save(out+'/BRCA_ML_Heldout_Results.xlsx');
console.log('Export complete');
