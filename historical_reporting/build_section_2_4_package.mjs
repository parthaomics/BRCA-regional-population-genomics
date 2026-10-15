import fs from 'node:fs/promises';
import {createRequire} from 'node:module';
import {pathToFileURL} from 'node:url';
const require=createRequire('C:/Users/parth/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/package.json');
const {Workbook,SpreadsheetFile}=await import(pathToFileURL(require.resolve('@oai/artifact-tool')).href);
const out='outputs/BRCA_Sections_2_4_3_4';
const col=n=>{let s='';for(n++;n>0;n=Math.floor((n-1)/26))s=String.fromCharCode(65+(n-1)%26)+s;return s;};
await fs.mkdir(out+'/previews',{recursive:true});
for(const [input,filename] of [['main_workbook_data.json','BRCA_Main_Tables_4_5.xlsx'],['supp_workbook_data.json','Supplementary_Dataset_S5_PCA_ML_Variant_Presentation.xlsx']]){
 const specs=JSON.parse(await fs.readFile(out+'/'+input,'utf8')),wb=Workbook.create();
 for(let si=0;si<specs.length;si++){
  const spec=specs[si],s=wb.worksheets.add(spec.name),last=col(spec.headers.length-1),end=6+spec.rows.length;
  s.showGridLines=false;
  s.getRange(`A1:${last}${end}`).format.font={name:'Arial',size:11,color:'#172A3A'};
  s.getRange('A2').values=[[spec.name==='Table 4'?'Table 4. Held-out super-population classification':spec.name==='Table 5'?'Table 5. Representative population-informative variants':spec.name]];
  s.getRange('A2').format.font={name:'Arial',size:15,bold:true,color:'#172A3A'};
  s.getRange(`A3:${col(Math.min(spec.headers.length-1,7))}4`).merge();
  s.getRange('A3').values=[[spec.note]];
  s.getRange(`A3:${col(Math.min(spec.headers.length-1,7))}4`).format={wrapText:true,verticalAlignment:'center',font:{name:'Arial',size:11,color:'#384C5D'}};
  const headers=spec.name==='Table 5'?['Gene','Dataset scope','Variant (GRCh38)','Top-50 recurrence (of 5)','Mean fold absolute SHAP','Maximum ALT AF difference','Highest VEP impact','cCRE class','GTEx target context','ClinVar label']:spec.headers.map(h=>h.replaceAll('_',' '));
  s.getRange(`A6:${last}${end}`).values=[headers,...spec.rows];
  s.getRange(`A6:${last}6`).format={fill:'#234766',font:{name:'Arial',size:11,bold:true,color:'#FFFFFF'},wrapText:true,rowHeight:75,verticalAlignment:'center',horizontalAlignment:'center'};
  s.getRange(`A7:A${end}`).format.rowHeight=spec.name==='Table 5'?44:23;
  for(let j=0;j<headers.length;j++){
   const c=col(j),h=spec.headers[j],numerical=spec.rows.some(r=>typeof r[j]==='number');
   let width=numerical?155:220;
   if(/dataset|scope|Dataset|Run|Comparison/.test(h))width=260;
   if(/variant_ID|Variant ID|variant_GRCh38/.test(h))width=430;
   if(h==='REF'||h==='ALT')width=330;
   if(/gene_names|gene_symbols|ClinVar|cCRE|eGene|tissues|context/.test(h))width=340;
   if(h==='Description')width=1250;
   if(spec.name==='Definitions and methods'){s.getRange(`A7:${last}${end}`).format.wrapText=true;s.getRange(`A7:A${end}`).format.rowHeight=62;}
   s.getRange(`${c}1:${c}6`).format.columnWidthPx=width;
   if(spec.name==='Table 5')s.getRange(`${c}7:${c}${end}`).format.wrapText=true;
   if(numerical){
    const fractional=spec.rows.some(r=>typeof r[j]==='number'&&!Number.isInteger(r[j]));
    let format=fractional?'0.0000':'#,##0';
    if(spec.name==='Table 4'&&h.startsWith('Accuracy'))format='0.00%';
    if(h.includes('SHAP')&&!/rank|folds|retained|used/.test(h))format='0.000000E+00';
    s.getRange(`${c}7:${c}${end}`).setNumberFormat(format);
   }
  }
  s.tables.add(`A6:${last}${end}`,true,`Table${si+1}`);
  if(spec.rows.length>10)s.freezePanes.freezeRows(6);
  if(spec.headers.length>10)s.freezePanes.freezeColumns(2);
 }
 wb.recalculate();
 for(const spec of specs){
  const last=col(Math.min(spec.headers.length-1,7));
  const preview=await wb.render({sheetName:spec.name,range:`A1:${last}${Math.min(10,6+spec.rows.length)}`,scale:1,format:'png'});
  await fs.writeFile(out+'/previews/'+spec.name.replaceAll(' ','_')+'.png',new Uint8Array(await preview.arrayBuffer()));
 }
 console.log((await wb.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#NUM!',options:{useRegex:true,maxResults:20},summary:filename+' error scan'})).ndjson);
 await(await SpreadsheetFile.exportXlsx(wb)).save(out+'/'+filename);
 console.log('Saved '+filename+'; sheets='+specs.length);
}
