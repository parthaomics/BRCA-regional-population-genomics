import fs from 'node:fs/promises';
import {createRequire} from 'node:module';
import {pathToFileURL} from 'node:url';
const require=createRequire('C:/Users/parth/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/package.json');
const {Workbook,SpreadsheetFile}=await import(pathToFileURL(require.resolve('@oai/artifact-tool')).href);
const out='outputs/BRCA_PCA_report';
const specs=JSON.parse(await fs.readFile(out+'/workbook_data.json','utf8'));
const wb=Workbook.create();
const col=n=>{let s='';for(n++;n;n=Math.floor((n-1)/26))s=String.fromCharCode(65+(n-1)%26)+s;return s;};
for(const spec of specs){
 const s=wb.worksheets.add(spec.name),last=col(spec.headers.length-1),end=5+spec.rows.length;
 s.showGridLines=false;
 s.getRange(`A1:${last}${end}`).format.font={name:'Arial',size:11,color:'#172A3A'};
 s.getRange('A2').values=[[spec.name==='Run summary'?'BRCA regional PCA':spec.name]];
 s.getRange('A2').format.font={size:16,bold:true};
 s.getRange(`A5:${last}${end}`).values=[spec.headers,...spec.rows];
 s.getRange(`A5:${last}5`).format={fill:'#234766',font:{name:'Arial',size:11,bold:true,color:'#FFFFFF'},wrapText:true,rowHeight:55,horizontalAlignment:'center',verticalAlignment:'center'};
 s.getRange(`A6:${last}${end}`).format.rowHeight=24;
 for(let j=0;j<spec.headers.length;j++){
  const c=col(j),h=spec.headers[j];
  const stringMax=spec.rows.reduce((m,r)=>typeof r[j]==='string'?Math.max(m,r[j].length):m,0);
  s.getRange(`${c}1:${c}${end}`).format.columnWidthPx=Math.max(112,stringMax*7+20,h==='Dataset'?195:0,h==='Super-population'?160:0,h==='Position'?135:0);
  const numeric=spec.rows.some(r=>typeof r[j]==='number');
  s.getRange(`${c}6:${c}${end}`).setNumberFormat(numeric ? h.startsWith('PC')&&h!=='PCs compared'&&h!=='PC'?'0.000000':h==='Eigenvalue'?'0.000000':h==='Mean squared cosine'?'0.0000':h.startsWith('Largest principal')?'0.00':h==='r2 threshold'?'0.0':'#,##0':'@');
  s.getRange(`${c}6:${c}${end}`).format.horizontalAlignment=numeric?'right':'left';
 }
 if(spec.rows.length>20){s.freezePanes.freezeRows(5);s.freezePanes.freezeColumns(spec.name==='PCA coordinates'?2:1);}
 s.tables.add(`A5:${last}${end}`,true,spec.name.replaceAll(' ','')+'Table');
}
const read=wb.worksheets.add('Read me');read.showGridLines=false;
const info=[
 ['Participants','2,503 participants in every run: AFR 660; AMR 347; EAS 504; EUR 503; SAS 489. NA20318 excluded as documented earlier.'],
 ['Regions','Gene boundaries and each gene plus 1 Mb on either side. Combined gene inventory 877 variants; combined extended inventory 20,943. Gene and extended inventories overlap.'],
 ['Software','PLINK v2.0.0-a.6.9 AVX2 (29 January 2025). Exact PCA, ten components, four threads; 8,000 MB memory setting.'],
 ['Initial pruning','50-variant windows, five-variant steps, r2 threshold 0.2. This is a marker-count window, not a 50-kb window.'],
 ['Broader pruning','500-kb windows, one-variant steps, r2 threshold 0.2. Combined and separate-locus runs. Broader pruning reduces redundancy but does not guarantee marker independence.'],
 ['PCA scope','Descriptive variation at these two loci. No genome-wide ancestry estimates, disease associations or machine-learning accuracy are inferred. Complete-cohort pruning here is not model feature selection.'],
 ['Subspace measure','Mean squared cosine = mean of squared singular values of QA-transpose QB, where QA and QB are orthonormal bases of centred PCA scores. Range 0 to 1; 1 means identical compared subspaces. This is not classification accuracy, a p-value or percentage of total variance explained.'],
 ['Principal angle','Largest angle between the compared subspaces, in degrees. Zero denotes identical subspaces. Measures are invariant to arbitrary PC sign changes and rotations within the compared subspaces. No universal significance cutoff is applied.'],
 ['Eigenvalues','Only the leading ten eigenvalues were exported. Their sum is not total variance, so PC axes show scores without variance-explained percentages.'],
 ['Interpretation','Leading two extended-region PCs are similar across pruning settings; gene-boundary configurations are more sensitive. Ten-PC configurations show lower concordance. Relatedness and population substructure remain possible influences.'],
 ['Sources','Original PLINK eigenvec, eigenval and pruned PVAR/PSAM outputs from steps 61 and 62; 1000 Genomes Phase 3 sample panel. Source fingerprints are preserved in PCA_report_source_SHA256.json alongside the report.'],
 ['Combined figure','Panels A/B: combined gene boundaries with 50-variant/500-kb pruning. Panels C/D: combined extended regions with the same settings. All panels contain 2,503 participants.'],
 ['Separate-locus figure','Panels A/B: BRCA1/BRCA2 gene boundaries. Panels C/D: BRCA1/BRCA2 plus 1 Mb flanks. All use 500-kb pruning and contain 2,503 participants.'],
 ['Figures','Colours indicate supplied super-population labels. PC signs are arbitrary and panel scales vary. Points are shuffled with a fixed seed for drawing order. Broad patterns are descriptive, not formal tests of cluster separation.']
];
read.getRange(`A1:B${5+info.length}`).format.font={name:'Arial',size:11,color:'#172A3A'};
read.getRange('A2').values=[['PCA definitions and interpretation']];read.getRange('A2').format.font={size:16,bold:true};
read.getRange(`A5:B${4+info.length}`).values=info;
read.getRange(`A5:A${4+info.length}`).format={columnWidthPx:200,font:{bold:true}};
read.getRange(`B5:B${4+info.length}`).format={columnWidthPx:900,wrapText:true};
read.getRange(`A5:B${4+info.length}`).format.rowHeight=65;
wb.recalculate();
console.log((await wb.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#NUM!',options:{useRegex:true,maxResults:10},maxChars:1000})).ndjson);
await fs.mkdir(out+'/previews',{recursive:true});
for(const spec of specs){
 const last=col(spec.headers.length-1);
 const blob=await wb.render({sheetName:spec.name,range:`A1:${last}${spec.name==='Run summary'?13:11}`,scale:1,format:'png'});
 await fs.writeFile(out+'/previews/'+spec.name.replaceAll(' ','_')+'.png',new Uint8Array(await blob.arrayBuffer()));
}
const b=await wb.render({sheetName:'Read me',range:'A1:B11',scale:1,format:'png'});
await fs.writeFile(out+'/previews/Read_me.png',new Uint8Array(await b.arrayBuffer()));
await (await SpreadsheetFile.exportXlsx(wb)).save(out+'/BRCA_PCA_Supporting_Results.xlsx');
console.log('Exported PCA workbook.');
