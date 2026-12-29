/* MolTable: Excel export with a picture of each structure (loads ExcelJS on demand).
   Part of the application, loaded in numbered order from index.html. */

/* Export Excel with a picture of each structure (ExcelJS is loaded only when you export) */
(function(){
'use strict';
const CAP=3000,IW=150,IH=105,dlg=$('ydlg');
let busy=false;
const scope=()=>document.querySelector('input[name=ys]:checked').value;
const countOf=w=>w==='sel'?rows.filter(r=>sel.has(r.i)).length:w==='all'?rows.length:view.length;
function upd(){
  const n=countOf(scope()),over=$('yImg').checked&&n>CAP;
  $('yHint').textContent=over
    ?n.toLocaleString()+' compounds is more than the '+CAP.toLocaleString()+' that can carry pictures. Choose a smaller set, or untick Structure images.'
    :'Pictures sit on the sheet and move with their rows. If you sort or filter inside Excel they can fall out of step, so sort in MolTable first. Exporting needs an internet connection the first time, to fetch the Excel library.';
  $('yOk').disabled=over||!n;
}
$('bXlsx').addEventListener('click',()=>{
  if(!rows.length){msg('Nothing to export yet.');return}
  $('ynSel').textContent=sel.size.toLocaleString();$('ynView').textContent=view.length.toLocaleString();$('ynAll').textContent=rows.length.toLocaleString();
  document.querySelectorAll('input[name=ys]').forEach(r=>{r.disabled=r.value==='sel'&&!sel.size;r.checked=r.value===(sel.size?'sel':'view')});
  upd();dlg.showModal();
});
dlg.addEventListener('change',upd);
$('yX').addEventListener('click',()=>dlg.close());
function loadScript(src){
  return new Promise((res,rej)=>{
    const t=document.createElement('script');t.src=src;t.onload=res;
    t.onerror=()=>rej(new Error('Could not load the Excel library. Check your connection and try again.'));
    document.head.appendChild(t);
  });
}
async function needExcel(){
  if(!window.ExcelJS)for(const u of [new URL('lib/exceljs.min.js',document.baseURI).href,'https://cdn.jsdelivr.net/npm/exceljs@4.4.0/dist/exceljs.min.js']){
    try{await loadScript(u)}catch(e){}
    if(window.ExcelJS)break;
  }
  if(!window.ExcelJS)throw new Error('The Excel library could not be loaded. Check that lib/exceljs.min.js is next to index.html, or go online and try again.');
}
const cvs=document.createElement('canvas');cvs.width=IW*2;cvs.height=IH*2;
async function toPng(smi){
  const svg=OCL.Molecule.fromSmiles(smi).toSVG(IW*2,IH*2),img=new Image();
  await new Promise((res,rej)=>{img.onload=res;img.onerror=()=>rej(new Error('image'));img.src='data:image/svg+xml;charset=utf-8,'+encodeURIComponent(svg)});
  const c=cvs.getContext('2d');c.fillStyle='#ffffff';c.fillRect(0,0,cvs.width,cvs.height);c.drawImage(img,0,0,cvs.width,cvs.height);
  return cvs.toDataURL('image/png');
}
const fmtOf=d=>d?'0.'+'0'.repeat(d):'0';
$('yOk').addEventListener('click',async()=>{
  const which=scope(),wImg=$('yImg').checked,wp=$('yProp').checked,wf=$('yFile').checked,wa=$('yAna').checked,wCol=$('yCol').checked;
  dlg.close();
  if(busy||loadBusy)return;
  const src=which==='sel'?rows.filter(r=>sel.has(r.i)):which==='all'?rows:view.slice(),n=src.length;
  if(!n){msg('There are no compounds to export.');return}
  if(wImg&&n>CAP){msg('Pictures are limited to '+CAP.toLocaleString()+' compounds. Choose a smaller set or untick Structure images.');return}
  busy=true;loadBusy=true;loadAbort=false;const rs=rows;let fails=0;
  try{
    msg('Loading the Excel library…');
    await needExcel();
    const calc=num.filter(c=>BASE.some(b=>b[0]===c[0])),fileN=num.filter(c=>!isCalc(c[0])),ana=num.filter(c=>ANA.has(c[0]));
    const cols=[];
    if(wImg)cols.push({h:'Structure',w:24,img:true});
    cols.push({h:'Name',w:24,get:r=>r.name||''});
    if(wp){
      cols.push({h:'SMILES',w:42,get:r=>r.smi},{h:'Formula',w:14,get:r=>r.formula});
      for(const c of calc)cols.push({h:c[1],w:11,k:c[0],get:r=>r.v[c[0]],fmt:fmtOf(c[2])});
    }
    if(wf){
      for(const c of fileN)cols.push({h:c[1],w:Math.max(11,Math.min(24,c[1].length+3)),k:c[0],get:r=>r.v[c[0]]});
      for(const k of txt)cols.push({h:k,w:18,get:r=>r.t[k]});
    }
    if(wa)for(const c of ana)cols.push({h:c[1],w:11,k:c[0],get:r=>r.v[c[0]],fmt:c[2]===0?'0':'0.00'});
    const wb=new ExcelJS.Workbook();wb.creator='MolTable';
    const ws=wb.addWorksheet('MolTable',{views:[Object.assign({state:'frozen',ySplit:1},wImg?{xSplit:1}:{})]});
    ws.columns=cols.map(c=>({header:c.h,width:c.w,style:Object.assign({alignment:{vertical:'middle'}},c.fmt?{numFmt:c.fmt}:{})}));
    const hr=ws.getRow(1);
    hr.height=22;hr.font={bold:true,color:{argb:'FF202224'}};
    hr.eachCell(c=>{c.fill={type:'pattern',pattern:'solid',fgColor:{argb:'FFFD7B41'}};c.alignment={vertical:'middle'}});
    ws.autoFilter={from:{row:1,column:1},to:{row:1,column:cols.length}};
    const st=performance.now();let t0=st;
    for(let i=0;i<n;i++){
      if(loadAbort)throw new Error('cancelled');
      if(rows!==rs)throw new Error('The compounds changed during the export, so it was stopped.');
      const r=src[i];
      const row=ws.addRow(cols.map(c=>{
        if(c.img)return null;
        const v=c.get(r);return v==null||(typeof v==='number'&&!isFinite(v))?null:v;
      }));
      if(wCol&&window.ccRgb)cols.forEach((c,ci)=>{if(!c.k)return;const v=r.v[c.k];if(v==null)return;const g=ccRgb(c.k,v);if(g)row.getCell(ci+1).fill={type:'pattern',pattern:'solid',fgColor:{argb:g}}});
      if(wImg){
        row.height=84;
        try{
          const id=wb.addImage({base64:await toPng(r.smi),extension:'png'});
          ws.addImage(id,{tl:{col:0.04,row:i+1+0.03},ext:{width:IW,height:IH},editAs:'oneCell'});
        }catch(e){fails++}
      }
      if(performance.now()-t0>40){msg('Exporting Excel: '+(wImg?'drawing structures and ':'')+'writing rows · '+(i+1).toLocaleString()+' of '+n.toLocaleString()+etaTxt(st,i+1,n));await tick();t0=performance.now()}
    }
    msg('Exporting Excel: building the file…');await tick();
    const buf=await wb.xlsx.writeBuffer();
    const a=document.createElement('a');
    a.href=URL.createObjectURL(new Blob([buf],{type:'application/vnd.openxmlformats-officedocument.spreadsheetml.sheet'}));
    a.download='moltable-export.xlsx';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),3000);
    msg('Exported '+n.toLocaleString()+' compounds to moltable-export.xlsx'+(fails?' ('+fails+' structure pictures could not be drawn and were left blank).':'.'));
  }catch(e){msg(e&&e.message==='cancelled'?'Excel export cancelled.':'Excel export failed: '+(e&&e.message||e))}
  finally{busy=false;loadBusy=false;const c=$('bCancelLoad');if(c)c.remove()}
});
})();
