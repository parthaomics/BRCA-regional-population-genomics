import fs from 'node:fs/promises';
import {createRequire} from 'node:module';
import {pathToFileURL} from 'node:url';
const require=createRequire('C:/Users/parth/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/package.json');
const {Workbook,SpreadsheetFile}=await import(pathToFileURL(require.resolve('@oai/artifact-tool')).href);
const out='outputs/BRCA_GTEx_summary',specs=JSON.parse(await fs.readFile(out+'/workbook_data.json','utf8'));
const wb=Workbook.create();
const col=n=>{let s='';for(n++;n;n=Math.floor((n-1)/26))s=String.fromCharCode(65+(n-1)%26)+s;return s;};
const notes={
 'BRCA2 expression eQTLs':'Ten gene-boundary variants with significant GTEx v8 BRCA2-expression associations in breast mammary tissue. Exact normalised GRCh38 allele matching. Nominal P values and ALT-allele slopes are reported; correlated variants are not independent causal signals.',
 'Target gene summary':'Target genes are identified using exact versioned GENCODE v26 IDs. Gene-boundary counts are included in extended-region counts. A regional eQTL match does not necessarily target its BRCA gene.',
 'Gene mapping':'All 98 original GTEx gene IDs mapped by exact versioned ID to GENCODE v26 gene records. Names are release-specific GENCODE labels and may differ from current HGNC symbols. Original gene IDs and gene coordinates retained.',
 'GTEx summary':'GTEx v8 significant single-tissue cis-eQTLs, six selected tissues. Normalised GRCh38 chromosome-position-REF-ALT matching. Gene and extended scopes overlap. Unique variants differ from association records; eGenes need not be BRCA genes.',
 'Tissue summary':'Distinct variants and variant-gene-tissue records per scope and tissue. Variants and eGenes may occur in multiple tissues; do not sum tissue counts to obtain unique totals. Significance is inherited from the supplied GTEx significant-association files.',
 'Matched records':'Each row is one original GTEx variant-gene-tissue association. Original versioned Ensembl gene IDs and every source field retained; gene names mapped exactly using GENCODE v26. Slope refers to the GTEx ALT allele. No matched significant record does not establish absence of an eQTL.'};
for(const spec of specs){
 const s=wb.worksheets.add(spec.name),last=col(spec.headers.length-1),end=5+spec.rows.length;
 s.showGridLines=false;s.getRange(`A1:${last}${end}`).format.font={name:'Arial',size:11,color:'#172A3A'};
 s.getRange('A2').values=[[spec.name]];s.getRange('A2').format.font={size:16,bold:true};
 s.getRange('A3:F3').merge();s.getRange('A3').values=[[notes[spec.name]]];s.getRange('A3:F3').format={wrapText:true,rowHeight:80};
 s.getRange(`A5:${last}${end}`).values=[spec.headers.map(h=>h.replaceAll('_',' ')),...spec.rows];
 s.getRange(`A5:${last}5`).format={fill:'#234766',font:{name:'Arial',size:11,bold:true,color:'#FFFFFF'},wrapText:true,rowHeight:70};
 for(let j=0;j<spec.headers.length;j++){
  const c=col(j),h=spec.headers[j];const longest=spec.rows.reduce((m,r)=>typeof r[j]==='string'?Math.max(m,r[j].length):m,0);
  s.getRange(`${c}1:${c}${end}`).format.columnWidthPx=typeof spec.rows[0][j]==='string'?Math.max(200,longest*7+25):200;
  const fmt=typeof spec.rows[0][j]==='number'?(h.includes('pval')?'0.000E+00':h.includes('slope')||h.endsWith('maf')?'0.000000':'#,##0'):'@';
  s.getRange(`${c}6:${c}${end}`).setNumberFormat(fmt);
 }
 s.getRange(`A6:${last}${end}`).format.rowHeight=25;s.freezePanes.freezeRows(5);s.freezePanes.freezeColumns(2);
}
const read=wb.worksheets.add('Read me');
const info=[['Source','https://gtexportal.org/home/downloads/adult-gtex/ ; GTEx v8 significant single-tissue cis-eQTL archive, downloaded 9 October 2026.'],['Tissues','Breast_Mammary_Tissue; Ovary; Prostate; Pancreas; Whole_Blood; Testis.'],['Verification','Archive size and source MD5 matched. Six gzip streams and b38 identifiers checked; local SHA256 fingerprints saved. All matched associations independently reconciled to the original tissue files.'],['Matching','153,944 unique chromosome 13/17 GTEx variants normalised against the verified GRCh38 FASTA with bcftools configured to stop on a REF mismatch. Exact allele-key matching; no allele swapping.'],['Input','20,943 study variants; gene-boundary datasets are subsets of the extended regions.'],['Results','4,201 unique matched study variants; 25,880 association records across the six tissues.'],['Interpretation','GTEx significance is inherited from its supplied significant-association files. Nominal p-values are not a new significance threshold. Spatial membership does not identify the eGene as BRCA1/BRCA2.'],['Gene annotation','Original GTEx versioned Ensembl gene IDs retained. All 98 gene IDs mapped exactly to GENCODE v26. BRCA1-region matches target other genes; ten BRCA2 gene-boundary variants have BRCA2-expression associations in breast mammary tissue.'],['Complete source','C:/BRCA_October26/analysis/annotation/GTEx/GTEx_matched_records.tsv ; complete source rows also retained as JSON in this source table.'],['Provenance','C:/BRCA_October26/metadata/GTEx_v8_download.json ; GTEx_v8_archive.sha256 ; GTEx_v8_tissue_files.sha256.']];
read.getRange('A1:B14').format.font={name:'Arial',size:11};read.getRange('A1:A14').format.columnWidthPx=220;read.getRange('B1:B14').format.columnWidthPx=1000;
read.getRange('A2').values=[['GTEx v8 annotation: verified results']];read.getRange('A2').format.font={size:16,bold:true};read.getRange('A5:B14').values=info;read.getRange('A5:B14').format={wrapText:true,rowHeight:65};read.getRange('A5:A14').format.font={bold:true};
wb.recalculate();await fs.mkdir(out+'/previews',{recursive:true});
for(const name of [...specs.map(s=>s.name),'Read me']){const blob=await wb.render({sheetName:name,range:name==='Read me'?'A1:B14':'A1:F10',scale:1,format:'png'});await fs.writeFile(out+'/previews/'+name.replaceAll(' ','_')+'.png',new Uint8Array(await blob.arrayBuffer()));}
await (await SpreadsheetFile.exportXlsx(wb)).save(out+'/GTEx_v8_Regulatory_Annotation.xlsx');
console.log('Exported GTEx workbook.');

