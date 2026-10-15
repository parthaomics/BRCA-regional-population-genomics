import fs from 'node:fs/promises';
import {createRequire} from 'node:module';
import {pathToFileURL} from 'node:url';
const require=createRequire('C:/Users/parth/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/package.json');
const {Workbook,SpreadsheetFile}=await import(pathToFileURL(require.resolve('@oai/artifact-tool')).href);
const out='outputs/BRCA_gnomAD_summary';
const specs=JSON.parse(await fs.readFile(out+'/workbook_data.json','utf8'));
const wb=Workbook.create();
const col=n=>{let s='';for(n++;n;n=Math.floor((n-1)/26))s=String.fromCharCode(65+(n-1)%26)+s;return s;};
const notes={
 'Match summary':'gnomAD v4.1 genomes: normalised GRCh38 chromosome-position-REF-ALT matching. PASS matches provide primary external frequency context; flagged/unfiltered matches are separate. Gene and extended scopes overlap and must not be added.',
 'Matched frequencies':'One row per matched study variant. All FILTER labels retained. Global AC, AF and AN plus available ancestry AF and AN are reported; blank frequency/count cells mean missing, not zero. nfe is non-Finnish European, not the entire 1000 Genomes EUR group.',
 'Quality labels':'Unique matched variants by original gnomAD FILTER label. PASS identifies the primary external context; other labels are retained for review. Counts for gene boundaries are included in extended-region counts.',
 'Unmatched variants':'No exact match in the extracted normalised records. This does not establish absence from gnomAD or AF=0. Extraction used a 10 kb boundary buffer; shifts beyond the extraction interval are not ruled out.'};
for(const spec of specs){
 const s=wb.worksheets.add(spec.name),last=col(spec.headers.length-1),end=5+spec.rows.length;
 s.showGridLines=false;s.getRange(`A1:${last}${end}`).format.font={name:'Arial',size:11,color:'#172A3A'};
 s.getRange('A2').values=[[spec.name]];s.getRange('A2').format.font={size:16,bold:true};
 s.getRange('A3:F3').merge();s.getRange('A3').values=[[notes[spec.name]]];s.getRange('A3:F3').format={wrapText:true,rowHeight:80};
 s.getRange(`A5:${last}${end}`).values=[spec.headers.map(h=>h.replaceAll('_',' ')),...spec.rows];
 s.getRange(`A5:${last}5`).format={fill:'#234766',font:{name:'Arial',size:11,bold:true,color:'#FFFFFF'},wrapText:true,rowHeight:70};
 for(let j=0;j<spec.headers.length;j++){
  const c=col(j),h=spec.headers[j],longest=spec.rows.reduce((m,r)=>typeof r[j]==='string'?Math.max(m,r[j].length):m,0);
  s.getRange(`${c}1:${c}${end}`).format.columnWidthPx=Math.max(200,longest*7+25);
  s.getRange(`${c}6:${c}${end}`).setNumberFormat(h.startsWith('gnomAD_AF')?'0.00000E+00':h.startsWith('gnomAD_AN')||h==='gnomAD_AC'||typeof spec.rows[0][j]==='number'?'#,##0':'@');
 }
 s.getRange(`A6:${last}${end}`).format.rowHeight=25;s.freezePanes.freezeRows(5);s.freezePanes.freezeColumns(2);
}
const read=wb.worksheets.add('Read me');
const info=[['Source','https://gnomad.broadinstitute.org/downloads ; pinned release gnomAD v4.1 genomes, GRCh38; source checked 9 October 2026.'],['Extraction','BRCA1 gene plus 1 Mb flanks and BRCA2 gene plus 1 Mb flanks, each with a further 10 kb buffer. Indexed remote extraction rather than complete chromosome download.'],['Normalisation','chr13/chr17 names changed to 13/17 for the verified Ensembl GRCh38 FASTA. No liftover. REF checks passed; all 519,850 chromosome 13 and 574,538 chromosome 17 small-variant records retained.'],['Matching','All 20,943 study variants retained in the status inventory. Exact normalised chromosome, position, REF, ALT matching. No allele swapping.'],['Results','20,926 matched variants: 20,427 PASS, 499 flagged/unfiltered-only. Seventeen unmatched variants. One matched gnomAD record per matched variant.'],['Validation','Matched AC/AN/AF values checked; all matched records and complete INFO fields independently reconciled to normalised source VCFs. Local file fingerprints checked. Full-chromosome checksums were not verified.'],['Missing data','Blank numeric cells are missing values. Unmatched variants are not assigned zero frequency or declared absent.'],['Ancestry labels','Original gnomAD ancestry suffixes retained: afr, amr, eas, nfe, sas and other available groups. nfe excludes Finnish individuals and is not synonymous with the complete 1000 Genomes EUR super-population.'],['Counts','Global AC plus global and ancestry-specific AF/AN shown. Complete original INFO, including ancestry AC and additional subsets, is retained in the source matched-record TSV.'],['Interpretation','External allele-frequency context, not formal replication or evidence of pathogenicity. Population labels and sampling differ; independence of study and gnomAD cohorts was not established.'],['Complete records','C:/BRCA_October26/analysis/annotation/gnomAD/gnomAD_exact_match_records.tsv'],['Field definitions','C:/BRCA_October26/analysis/annotation/gnomAD/gnomAD_frequency_field_definitions.txt'],['Provenance','C:/BRCA_October26/metadata/gnomAD_genomes_v4.1_sources.json ; gnomAD_regional_extraction.tsv ; gnomAD_regional_files.sha256.']];
read.getRange('A1:B17').format.font={name:'Arial',size:11};read.getRange('A1:A17').format.columnWidthPx=220;read.getRange('B1:B17').format.columnWidthPx=1000;
read.getRange('A2').values=[['gnomAD genome frequencies: verified results']];read.getRange('A2').format.font={size:16,bold:true};read.getRange('A5:B17').values=info;read.getRange('A5:B17').format={wrapText:true,rowHeight:65};read.getRange('A5:A17').format.font={bold:true};
wb.recalculate();await fs.mkdir(out+'/previews',{recursive:true});
for(const name of [...specs.map(s=>s.name),'Read me']){const blob=await wb.render({sheetName:name,range:name==='Read me'?'A1:B17':'A1:F10',scale:1,format:'png'});await fs.writeFile(out+'/previews/'+name.replaceAll(' ','_')+'.png',new Uint8Array(await blob.arrayBuffer()));}
await (await SpreadsheetFile.exportXlsx(wb)).save(out+'/gnomAD_v4_1_External_Frequencies.xlsx');console.log('Exported gnomAD workbook.');
