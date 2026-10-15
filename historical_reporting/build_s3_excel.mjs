import fs from 'node:fs/promises';
import {createRequire} from 'node:module';
import {pathToFileURL} from 'node:url';
const require=createRequire('C:/Users/parth/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/package.json');
const {Workbook,SpreadsheetFile}=await import(pathToFileURL(require.resolve('@oai/artifact-tool')).href);
const root='C:/BRCA_October26';
const out='C:/Users/parth/Documents/Codex/2026-10-07/co/outputs/BRCA_excel_tables';
await fs.mkdir(out,{recursive:true});await fs.mkdir('work/s3_previews',{recursive:true});
const wb=Workbook.create();
const sheets=[
 ['LD decay','tables/LD_decay_10kb.tsv','Complete non-cumulative 10 kb bins. Distance zero denotes same-position pairs; valid r² values were retained down to zero.'],
 ['LD pair counts','tables/LD_report_summary.tsv','Gene-boundary and gene + 1 Mb analyses in each super-population. Maximum analysed pair distance is 1 Mb.'],
 ['Block sensitivity','tables/gene_block_sensitivity_summary.tsv','SNP-only versus SNP-and-indel gene-boundary block detection. Input counts precede the block procedure’s within-population MAF ≥5% restriction.'],
 ['All block details','tables/gene_block_details.tsv','Complete marker content of SNP-only and mixed-marker blocks. Same-position markers are diagnostics, not proven errors.'],
 ['Block definitions','tables/haplotypes/block_definitions.tsv','Twenty distinct SNP-only marker sets used for phased haplotype counting. Defining populations record discovery provenance.'],
 ['Marker order','tables/haplotypes/block_marker_order.tsv','Ordered SNPs and REF/ALT alleles for each haplotype marker set. Haplotype code 0 denotes REF; 1 denotes ALT.'],
 ['All haplotypes','tables/haplotypes/block_haplotype_frequencies.tsv','All observed haplotypes, without 1% display filtering. Frequencies are proportions stored numerically and displayed as percentages.'],
 ['Phase checks','tables/phased_gene_SNP_checks.tsv','Verification of 2,503 sample IDs, complete genotypes, heterozygote phase and block-marker coverage.']
];
const textFields=new Set(['gene','dataset','population','analysis','variant_ID','variant_IDs','block_ID','haplotype_ID','REF_ALT_code','defining_populations','REF','ALT']);
function col(i){let s='';for(i++;i>0;i=Math.floor((i-1)/26))s=String.fromCharCode(65+(i-1)%26)+s;return s;}
async function read(path){const lines=(await fs.readFile(root+'/'+path,'utf8')).replace(/^\uFEFF/,'').trim().split(/\r?\n/);const headers=lines.shift().split('\t');const rows=lines.map(line=>line.split('\t').map((v,i)=>textFields.has(headers[i])?v:Number(v)));if(rows.some(r=>r.length!==headers.length||r.some(v=>typeof v==='number'&&!Number.isFinite(v))))throw Error('Malformed source '+path);return {headers,rows};}
const readme=wb.worksheets.add('Read me');readme.showGridLines=false;readme.tabColor='#52758B';
readme.getRange('A1:B25').format.font={name:'Arial',size:11,color:'#172A3A'};readme.getRange('A1:A25').format.columnWidthPx=230;readme.getRange('B1:B25').format.columnWidthPx=900;
readme.getRange('A2').values=[['Supplementary Dataset S3']];readme.getRange('A2').format.font={name:'Arial',size:16,bold:true};readme.getRange('A3').values=[['Complete LD and phased haplotype results']];
const notes=[
 ['Scope','Complete data supporting Section 3.2 and Supplementary Table S2. This workbook is Supplementary Dataset S3, not Supplementary Table S3.'],
 ['Coordinates','GRCh38, 1-based inclusive. Gene + 1 Mb windows extend from each gene boundary.'],
 ['Primary cohort','2,503 individuals: AFR 660, AMR 347, EAS 504, EUR 503 and SAS 489. One documented child excluded; third-order pedigree links retained. Genetic unrelatedness not established.'],
 ['LD','PLINK2 genotype-based r², within-group polymorphic variants, pair separation ≤1 Mb and no positive r² threshold. LD bins are non-cumulative.'],
 ['Block detection','Gene boundaries only. Gabriel/Haploview D′ confidence-interval definition, within-population MAF ≥5%. SNP-only blocks used for phased frequency counting; mixed markers used for sensitivity.'],
 ['Haplotype coding','REF_ALT_code is TEXT. Preserve leading zeros and use Marker order to map each position to REF (0) or ALT (1). Strings may exceed Excel’s numeric precision and must never be converted to numbers.'],
 ['Frequency units','Frequency cells store proportions from 0 to 1 and display percentages. Count cells are observed chromosome copies; denominators are AFR 1,320, AMR 694, EAS 1,008, EUR 1,006 and SAS 978.'],
 ['Interpretation','All observed haplotypes are retained. Marker sets may overlap and differ in size. Frequencies are conditional on source computational phase. No disease associations, significance tests or phase uncertainty estimates are supplied.'],
 ['Variants in blocks','Marker counts in mixed-marker block details include SNPs and indels. Same-position diagnostic fields do not establish genotype errors.'],
 ['Sources','Stored results from the GRCh38 high-coverage 1000 Genomes phased release, 22 April 2022; original Phase 3 panel used for population labels. All source-result values are retained.'],
 ['Source publication','Byrska-Bishop et al. (2022), Cell 185:3426–3440.e19. https://doi.org/10.1016/j.cell.2022.08.004'],
 ['Software definitions','https://www.cog-genomics.org/plink/2.0/ld and https://www.cog-genomics.org/plink/1.9/ld#blocks']
];
readme.getRange(`A5:B${4+notes.length}`).values=notes;readme.getRange(`A5:A${4+notes.length}`).format.font={bold:true};readme.getRange(`A5:B${4+notes.length}`).format.wrapText=true;readme.getRange(`A5:B${4+notes.length}`).format.verticalAlignment='top';
for(let i=0;i<notes.length;i++)readme.getRange(`A${i+5}:B${i+5}`).format.rowHeight=64;
const manifests=[];const imported={};
for(const [name,path,context] of sheets){
 const {headers,rows}=await read(path);imported[name]={headers,rows};
 const s=wb.worksheets.add(name);s.showGridLines=false;
 const end=5+rows.length,last=col(headers.length-1);
 s.getRange(`A1:${last}${end}`).format.font={name:'Arial',size:11,color:'#172A3A'};
 s.getRange(`A1:${last}${end}`).format.verticalAlignment='center';
 s.getRange('A2').values=[[name]];s.getRange('A2').format.font={name:'Arial',size:15,bold:true};
 s.getRange(`A3:${last}3`).merge();s.getRange('A3').values=[[context]];s.getRange(`A3:${last}3`).format.wrapText=true;s.getRange(`A3:${last}3`).format.rowHeight=42;
 s.getRange(`A5:${last}${end}`).values=[headers,...rows];
 s.getRange(`A5:${last}5`).format={fill:'#234766',font:{name:'Arial',size:11,bold:true,color:'#FFFFFF'},wrapText:true,horizontalAlignment:'center',verticalAlignment:'center',rowHeight:60};
 for(let i=0;i<headers.length;i++){
  const h=headers[i],c=col(i),body=s.getRange(`${c}6:${c}${end}`);
  const isText=textFields.has(h);
  const width=h==='variant_IDs'?2000:h==='REF_ALT_code'?520:['haplotype_ID','variant_ID'].includes(h)?250:h==='block_ID'?165:h.includes('frequency')||h.includes('fraction')?155:h.includes('phased')||h.includes('genotype')?195:155;
  s.getRange(`${c}1:${c}${end}`).format.columnWidthPx=width;
  body.setNumberFormat(isText?'@':h.startsWith('frequency_')||h.startsWith('fraction_')?'0.00%':h==='mean_r2'?'0.000000':'#,##0');
  body.format.horizontalAlignment=isText?'left':'right';body.format.wrapText=isText;
 }
 s.getRange(`A6:${last}${end}`).format.rowHeight=28;
 const wideIndex=headers.findIndex(h=>h==='REF_ALT_code'||h==='variant_IDs');
 if(wideIndex>=0){for(let i=0;i<rows.length;i++){
  const characters=rows[i][wideIndex].length;const capacity=headers[wideIndex]==='REF_ALT_code'?68:270;
  s.getRange(`A${i+6}:${last}${i+6}`).format.rowHeight=Math.max(28,Math.min(409,Math.ceil(characters/capacity)*16+10));
 }}
 s.freezePanes.freezeRows(5);s.freezePanes.freezeColumns(Math.min(3,headers.length));
 // Reconcile every cell to the typed source data, including full allele strings.
 const actual=s.getRange(`A6:${last}${end}`).values;
 for(let i=0;i<rows.length;i++)for(let j=0;j<headers.length;j++)if(actual[i][j]!==rows[i][j])throw Error('Source mismatch '+name+' '+i+' '+j);
 manifests.push({sheet:name,rows:rows.length,columns:headers.length});
}
// Check population denominators and frequency sums using the complete data.
const h=imported['All haplotypes'];const index=x=>h.headers.indexOf(x);const groups=new Map();
for(const r of h.rows){const key=r[index('block_ID')];if(!groups.has(key))groups.set(key,[]);groups.get(key).push(r);if(r[index('total_count')]!==['AFR','AMR','EAS','EUR','SAS'].reduce((n,p)=>n+r[index('count_'+p)],0))throw Error('Total count mismatch');}
for(const rr of groups.values())for(const [p,n] of [['AFR',1320],['AMR',694],['EAS',1008],['EUR',1006],['SAS',978]]){
 const count=rr.reduce((a,r)=>a+r[index('count_'+p)],0),frequency=rr.reduce((a,r)=>a+r[index('frequency_'+p)],0);
 if(count!==n||Math.abs(frequency-1)>1e-10)throw Error('Frequency denominator mismatch');
 for(const r of rr)if(Math.abs(r[index('frequency_'+p)]-r[index('count_'+p)]/n)>1e-12)throw Error('Frequency/count mismatch');
}
if(groups.size!==20)throw Error('Expected 20 marker sets');
wb.recalculate();
await fs.writeFile('work/s3_manifest.json',JSON.stringify(manifests,null,2));
for(const name of ['Read me',...sheets.map(x=>x[0])]){
 const s=wb.worksheets.getItem(name);const n=name==='Read me'?2:imported[name].headers.length;
 const preview=await wb.render({sheetName:name,range:`A1:${col(n-1)}${name==='Read me'?16:Math.min(imported[name].rows.length+5,10)}`,scale:1,format:'png'});
 await fs.writeFile('work/s3_previews/'+name.replaceAll(' ','_')+'.png',new Uint8Array(await preview.arrayBuffer()));
}
const scan=await wb.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#N/A|#NUM!|#NULL!|#SPILL!|#CALC!',options:{useRegex:true,maxResults:20},maxChars:1000});
await fs.writeFile('work/s3_check.txt',scan.ndjson);
const xlsx=await SpreadsheetFile.exportXlsx(wb);await xlsx.save(out+'/Supplementary_Dataset_S3_Complete_LD_Haplotypes.xlsx');
console.log(JSON.stringify(manifests));console.log('All source cells, 20 haplotype definitions and five population denominators verified.');console.log(scan.ndjson);
