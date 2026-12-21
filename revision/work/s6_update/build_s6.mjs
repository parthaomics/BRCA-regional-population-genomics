import fs from 'node:fs/promises';
import {createRequire} from 'node:module';
import {pathToFileURL} from 'node:url';
const runtime='C:/Program Files/WindowsApps/OpenAI.CodexPrimaryRuntime.v26-1205-35-0_26.1205.35.0_x64__3k8sg7r9htsxt/dependencies/node/';
const resolveRuntime=createRequire(runtime+'package.json');
const {Workbook,SpreadsheetFile,FileBlob}=await import(pathToFileURL(resolveRuntime.resolve('@oai/artifact-tool')).href);
const output='C:/Users/parth/Documents/Codex/2026-10-07/co/outputs/S6_Update_2026_12_05';
await fs.mkdir(output,{recursive:true});
const mode=process.argv[2]||'source';
if(mode==='source'){
  const original=await SpreadsheetFile.importXlsx(await FileBlob.load('C:/BRCA_November2026/BMJCCGC/Sup_Fig_Tables/Supplementary_Table_S6.xlsx'));
  for(const [sheet,range,name] of [['Heldout intervals','A1:G12','source_intervals.png'],['Definitions and methods','A1:B10','source_definitions.png']]){
    const image=await original.render({sheetName:sheet,range,scale:1,format:'png'});
    await fs.writeFile(output+'/'+name,new Uint8Array(await image.arrayBuffer()));
  }
  console.log('Original reference ranges rendered. No source workbook edits.');
}else if(mode==='build'){
  const spec=JSON.parse(await fs.readFile(output+'/payload.json','utf8'));
  const workbook=Workbook.create();const locations=[];
  const letters=(number)=>{let s='';for(let n=number;n>0;n=Math.floor((n-1)/26))s=String.fromCharCode(65+(n-1)%26)+s;return s;};
  let tableIndex=0;
  for(const entry of spec.sheets){
    const sheet=workbook.worksheets.add(entry.name);sheet.showGridLines=true;
    const ncols=Math.max(...entry.sections.map(s=>s.layout?8:s.headers.length));
    const last=letters(ncols);const positions=[];
    let row=6;
    for(let j=0;j<entry.sections.length;j++){
      const section=entry.sections[j];
      if(j>0){
        row+=3;
        sheet.getRange(`A${row}`).values=[[section.title]];
        sheet.getRange(`A${row}:${last}${row}`).format.font={name:'Arial',size:12,bold:true,color:'#000000'};
        sheet.getRange(`A${row}:${last}${row}`).format.rowHeight=30;
        row+=2;
      }
      const start=row,end=row+section.rows.length;
      positions.push({title:section.title,header:start,firstData:start+1,lastData:end,columns:section.headers.length,layout:section.layout||null});
      const values=[section.headers,...section.rows];
      const range=sheet.getRangeByIndexes(start-1,0,values.length,section.headers.length);
      range.values=values;
      range.format.font={name:'Arial',size:11,color:'#000000'};
      range.format.fill='#FFFFFF';range.format.rowHeight=23.15;
      range.format.borders={preset:'all',style:'thin',color:'#000000'};
      const header=sheet.getRangeByIndexes(start-1,0,1,section.headers.length);
      header.format.font={name:'Arial',size:11,bold:true,color:'#000000'};
      header.format.horizontalAlignment='center';header.format.verticalAlignment='center';
      header.format.wrapText=true;header.format.rowHeight=58;
      for(let c=0;c<section.headers.length;c++){
        const body=sheet.getRangeByIndexes(start,c,section.rows.length,1);
        body.format.horizontalAlignment=section.kinds[c]==='text'?'left':'right';
        body.format.verticalAlignment='center';body.format.wrapText=true;
        if(section.kinds[c]!=='text')body.setNumberFormat(section.kinds[c]==='int'?'#,##0':'0.0000');
      }
      if(section.layout){
        const from=section.layout==='wide_description'?'B':'C';
        for(let r=start;r<=end;r++){
          const span=sheet.getRange(`${from}${r}:H${r}`);span.merge();
          span.format.font={name:'Arial',size:11,bold:r===start,color:'#000000'};
          span.format.fill='#FFFFFF';span.format.wrapText=true;
          span.format.verticalAlignment='center';span.format.horizontalAlignment=r===start?'center':'left';
          span.format.borders={preset:'outside',style:'thin',color:'#000000'};
          sheet.getRange(`A${r}:H${r}`).format.rowHeight=r===start?58:62.15;
        }
      }else{
        const table=sheet.tables.add(`A${start}:${letters(section.headers.length)}${end}`,true,`ControlsTable${++tableIndex}`);
        table.style='TableStyleLight1';table.showFilterButton=false;
      }
      row=end+1;
    }
    // Match the retained S6 opening layout rather than new-workbook defaults.
    sheet.getRange(`A1:${last}5`).format.fill='#FFFFFF';
    sheet.getRange(`A2:${last}2`).format.font={name:'Arial',size:12,bold:true,color:'#000000'};
    sheet.getRange('A2').values=[[entry.name]];sheet.getRange(`A2:${last}2`).format.rowHeight=30;
    sheet.getRange(`A3:${last}4`).merge();sheet.getRange('A3').values=[[entry.note]];
    sheet.getRange(`A3:${last}4`).format.font={name:'Arial',size:11,color:'#000000'};
    sheet.getRange(`A3:${last}4`).format.wrapText=true;sheet.getRange(`A3:${last}4`).format.verticalAlignment='center';
    for(let c=0;c<ncols;c++){
      const widths=entry.sections.filter(s=>!s.layout).map(s=>s.widths[c]||19.33);
      let width=Math.max(19.33,...widths);
      if(entry.name==='Panel design')width=[42,27.5,25,24,20,20,20,23][c];
      sheet.getRange(`${letters(c+1)}1:${letters(c+1)}${row}`).format.columnWidth=width;
    }
    // Long text in panel identifiers and source names can wrap without clipping.
    for(const p of positions){
      if(p.layout)continue;
      const section=entry.sections.find(s=>s.title===p.title);
      const widths=Array.from({length:section.headers.length},(_,c)=>entry.name==='Panel design'?[42,27.5,25,24,20,20,20,23][c]:Math.max(19.33,...entry.sections.filter(s=>!s.layout).map(s=>s.widths[c]||19.33)));
      for(let r=0;r<section.rows.length;r++){
        let lines=1;
        section.rows[r].forEach((v,c)=>{if(typeof v==='string')lines=Math.max(lines,Math.ceil(v.length/(widths[c]*0.85)));});
        if(lines>1)sheet.getRange(`A${p.firstData+r}:${letters(section.headers.length)}${p.firstData+r}`).format.rowHeight=Math.max(23.15,lines*15.5+5);
      }
    }
    locations.push({name:entry.name,lastRow:row-1,lastColumn:ncols,sections:positions});
    console.log('AUTHORED',entry.name,'rows',row-1);
  }
  workbook.recalculate();
  const file=await SpreadsheetFile.exportXlsx(workbook);await file.save(output+'/new_sheets.xlsx');
  await fs.writeFile(output+'/locations.json',JSON.stringify(locations,null,2));
  for(const item of locations){
    const preview=await workbook.render({sheetName:item.name,range:`A1:${letters(Math.min(item.lastColumn,9))}15`,scale:1,format:'png'});
    await fs.writeFile(output+'/'+item.name.replaceAll(' ','_')+'_preview.png',new Uint8Array(await preview.arrayBuffer()));
  }
  const errors=await workbook.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#NUM!|#NULL!|#SPILL!|#CALC!',options:{useRegex:true,maxResults:30},maxChars:1500});
  console.log('ERROR_SCAN',errors.ndjson);
  console.log('Six new sheets exported and rendered.');
}else if(mode==='final-preview'){
  const book=await SpreadsheetFile.importXlsx(await FileBlob.load(output+'/Supplementary_Table_S6.xlsx'));
  const locations=JSON.parse(await fs.readFile(output+'/locations.json','utf8'));
  const letters=(number)=>{let s='';for(let n=number;n>0;n=Math.floor((n-1)/26))s=String.fromCharCode(65+(n-1)%26)+s;return s;};
  for(const sheet of locations){
    const preview=await book.render({sheetName:sheet.name,range:`A1:${letters(sheet.lastColumn)}13`,scale:1,format:'png'});
    await fs.writeFile(output+'/final_'+sheet.name.replaceAll(' ','_')+'.png',new Uint8Array(await preview.arrayBuffer()));
  }
  const image=await book.render({sheetName:'Definitions and methods',range:'A19:B25',scale:1,format:'png'});
  await fs.writeFile(output+'/updated_definitions_preview.png',new Uint8Array(await image.arrayBuffer()));
  console.log('Updated definitions rendered.');
}else throw new Error('Unknown mode');
