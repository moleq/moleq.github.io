/* MolTable: SDF and CSV export, file import and large-file streaming.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- SDF export ---------- */
const ANA=new Set(['sim','cluster','pc1','pc2','copies',...DPK]);
$('bSdf').onclick=()=>{
  if(!rows.length){msg('Nothing to export yet.');return}
  $('xnSel').textContent=sel.size.toLocaleString();$('xnView').textContent=view.length.toLocaleString();$('xnAll').textContent=rows.length.toLocaleString();
  const rs=document.querySelectorAll('input[name=xs]');
  rs.forEach(r=>{r.disabled=r.value==='sel'&&!sel.size;r.checked=r.value===(sel.size?'sel':'view')});
  $('xdlg').showModal();
};
$('xX').onclick=()=>$('xdlg').close();
let sdfBusy=false;
$('xOk').onclick=async()=>{
  const which=document.querySelector('input[name=xs]:checked').value,wp=$('xProp').checked,wf=$('xFile').checked,wa=$('xAna').checked;
  $('xdlg').close();
  if(sdfBusy)return;
  const src=which==='sel'?rows.filter(r=>sel.has(r.i)):which==='all'?rows:view.slice();
  if(!src.length){msg('There are no compounds to export.');return}
  sdfBusy=true;const rs=rows,n=src.length,out=[],st=performance.now();let t0=st,bad=0;
  const clean=t=>String(t).replace(/[<>\r\n]+/g,' ').trim();
  const val=v=>typeof v==='number'?String(+v.toPrecision(8)):clean(v);
  const calcCols=num.filter(c=>BASE.some(b=>b[0]===c[0]));
  const fileCols=num.filter(c=>!isCalc(c[0])),anaCols=num.filter(c=>ANA.has(c[0]));
  try{
    for(let i=0;i<n;i++){
      if(rows!==rs)return;
      const r=src[i];
      try{
        const m=OCL.Molecule.fromSmiles(r.smi);
        try{m.inventCoordinates()}catch(e){}
        const mb=m.toMolfile().split(/\r?\n/);mb[0]=clean(r.name||'Compound '+(r.i+1));
        let b=mb.join('\n');if(!/M  END\s*$/.test(b))b+='\nM  END';
        const f=[];
        const add=(k,v)=>{if(v==null||v==='')return;f.push('> <'+clean(k)+'>\n'+val(v)+'\n')};
        if(wp){add('SMILES',r.smi);add('Formula',r.formula);for(const[k,l]of calcCols)add(l,r.v[k])}
        if(wf){for(const[k,l]of fileCols)add(l,r.v[k]);for(const k of txt)add(k,r.t[k])}
        if(wa)for(const[k,l]of anaCols)add(l,r.v[k]);
        out.push(b.replace(/\s+$/,'')+'\n'+(f.length?f.join('')+'\n':'')+'$$$$\n');
      }catch(e){bad++}
      if(performance.now()-t0>40){msg('Exporting SDF: generating 2D structures and data fields · '+(i+1).toLocaleString()+' of '+n.toLocaleString()+etaTxt(st,i+1,n));await tick();t0=performance.now()}
    }
    const a=document.createElement('a');a.href=URL.createObjectURL(new Blob(out,{type:'chemical/x-mdl-sdfile'}));
    a.download='moltable-export.sdf';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),2000);
    msg('Exported '+out.length.toLocaleString()+' compounds to moltable-export.sdf'+(bad?' ('+bad+' could not be converted and were left out).':'.'));
  }catch(e){msg('SDF export failed: '+(e&&e.message||e))}
  finally{sdfBusy=false}
};

/* ---------- import / export ---------- */
$('bPaste').onclick=()=>$('dlg').showModal();
$('dX').onclick=()=>$('dlg').close();
$('dOk').onclick=()=>{const t=$('ta').value;$('dlg').close();if(t.trim())load(parseText(t))};
$('bSample').onclick=()=>{if($('dlg').open)$('dlg').close();load(parseText(SAMPLE))};
const ACC_ALL=$('file').accept,ACC={data:'.smi,.txt,.csv,.tsv,.sdf',proj:'.moltable,.moltableproj,.gz,.json'};
function openPick(kind){$('file').accept=ACC[kind]||ACC_ALL;$('file').click()}
$('file').closest('label').addEventListener('click',()=>{$('file').accept=ACC_ALL});
async function openAny(f){
  msg('Reading '+f.name+'…');
  if(/\.(moltable|moltableproj|gz|json)$/i.test(f.name)){await openCache(f);return}
  loadBusy=true;loadAbort=false;
  try{
    const t=await readText(f);if(t==null)return;
    const items=f.size>8e6?await parseBig(t,f.name):parseText(t,f.name);
    await load(items);
  }catch(e){msg(e&&e.message==='cancelled'?'Loading cancelled.':'Could not read '+f.name+': '+(e&&e.message||e))}
  finally{loadBusy=false;const c=$('bCancelLoad');if(c)c.remove()}
}
$('file').addEventListener('change',async e=>{
  const f=e.target.files[0];$('file').accept=ACC_ALL;if(!f)return;
  await openAny(f);e.target.value='';
});
const hasFiles=e=>e.dataTransfer&&[...e.dataTransfer.types].includes('Files');
document.addEventListener('dragover',e=>{if(hasFiles(e))e.preventDefault()});
document.addEventListener('drop',e=>{if(!hasFiles(e))return;e.preventDefault();const f=e.dataTransfer.files[0];if(f)openAny(f)});
$('bExp').onclick=()=>{
  if(!rows.length){msg('Nothing to export yet.');return}
  const src=sel.size?view.filter(r=>sel.has(r.i)):view;
  const q=s=>'"'+String(s==null?'':s).replace(/"/g,'""')+'"';
  const hd=['smiles','name','formula',...num.map(c=>c[1]),...txt];
  const lines=[hd.map(q).join(',')].concat(src.map(r=>[r.smi,r.name,r.formula,...num.map(c=>r.v[c[0]]==null?'':r.v[c[0]]),...txt.map(k=>r.t[k])].map(q).join(',')));
  const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([lines.join('\n')],{type:'text/csv'}));
  a.download='moltable-export.csv';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000);
};

/* ---------- large files: streamed read, chunked parse, cancel ---------- */
const yieldUI=()=>new Promise(r=>setTimeout(r));
$('msg').addEventListener('click',e=>{if(e.target.id==='bCancelLoad'){loadAbort=true;e.target.disabled=true;e.target.textContent='Cancelling…'}});
async function readText(f){
  if(f.size>450e6){msg('This file is about '+Math.round(f.size/1048576)+' MB, more than a browser can hold as text (roughly 450 MB). Please split it into parts of 200,000 compounds or fewer.');return null}
  if(!f.stream||!window.TextDecoder)return await f.text();
  const rd=f.stream().getReader(),dec=new TextDecoder(),parts=[];let got=0,t0=performance.now();
  try{
    for(;;){
      if(loadAbort)throw new Error('cancelled');
      const {done,value}=await rd.read();if(done)break;
      parts.push(dec.decode(value,{stream:true}));got+=value.length;
      if(performance.now()-t0>100){msg('Reading '+f.name+' · '+(got/1048576).toFixed(0)+' of '+(f.size/1048576).toFixed(0)+' MB');t0=performance.now();await yieldUI()}
    }
  }catch(e){try{rd.cancel()}catch(x){}throw e}
  parts.push(dec.decode());return parts.join('');
}
async function parseBig(t,fname){
  const st=performance.now();let t0=st;
  if(/\$\$\$\$/.test(t)||/\.sdf$/i.test(fname||'')){
    const out=[];let p=0;
    while(p<t.length){
      if(loadAbort)throw new Error('cancelled');
      const e=t.indexOf('$$$$',p),b=t.slice(p,e<0?t.length:e);
      p=e<0?t.length:e+4;if(t[p]==='\r')p++;if(t[p]==='\n')p++;
      if(b.trim())out.push(sdfBlock(b));
      if(performance.now()-t0>40){msg('Parsing '+fname+' · '+out.length.toLocaleString()+' structures read ('+Math.round(p/t.length*100)+'%)');await yieldUI();t0=performance.now()}
    }
    return out;
  }
  const L=t.split(/\r?\n/).filter(l=>l.trim()&&!l.startsWith('#'));
  if(!L.length)return[];
  const d=L[0].includes('\t')?'\t':(L[0].includes(',')?',':null);
  const hdr=!!d&&split(L[0],d).some(s=>/smiles/i.test(s)),out=[],CH=20000;
  for(let i=hdr?1:0;i<L.length;i+=CH){
    if(loadAbort)throw new Error('cancelled');
    for(const r of parseText((hdr?L[0]+'\n':'')+L.slice(i,i+CH).join('\n'),fname))out.push(r);
    msg('Parsing '+fname+' · '+Math.min(i+CH,L.length).toLocaleString()+' of '+L.length.toLocaleString()+' lines'+etaTxt(st,Math.min(i+CH,L.length),L.length));
    await yieldUI();
  }
  return out;
}
