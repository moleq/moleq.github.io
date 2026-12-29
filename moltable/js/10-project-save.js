/* MolTable: Save and reopen project files.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- save and reopen calculated data ---------- */
const FPL={morgan:'Circular ECFP4-like',morgan3:'Circular ECFP6-like',morgan1:'Circular ECFP2-like',ap:'Atom pairs',tt:'Topological torsions',path:'Linear paths',ocl:'OpenChemLib FragFp',fcfp:'Feature circular FCFP4-like',fcfp3:'Feature circular FCFP6-like',maccs:'MACCS-style structural keys',pharm:'Pharmacophore pairs (Gobbi-style 2D)',tpp:'Topological pharmacophore pairs'};
function f2b(a){const u=new Uint8Array(a.buffer,a.byteOffset,a.byteLength);let s='';for(let i=0;i<u.length;i+=8192)s+=String.fromCharCode.apply(null,u.subarray(i,i+8192));return btoa(s)}
function b2f(b){const s=atob(b),u=new Uint8Array(s.length);for(let i=0;i<s.length;i++)u[i]=s.charCodeAt(i);return new Int32Array(u.buffer)}
const canGz=typeof CompressionStream!=='undefined'&&typeof DecompressionStream!=='undefined';
async function gz(str){return await new Response(new Blob([str]).stream().pipeThrough(new CompressionStream('gzip'))).blob()}
async function gunz(buf){return await new Response(new Blob([buf]).stream().pipeThrough(new DecompressionStream('gzip'))).text()}
function cEst(){
  const k=$('cfp').querySelectorAll('input:checked').length,mb=rows.length*(0.3+k*0.45+($('cScaf').checked?0.1:0))/1024;
  $('cEst').textContent=rows.length.toLocaleString()+' compounds, roughly '+(mb<1?'under 1':Math.round(mb))+' MB before compression.';
}
$('bSave').onclick=()=>{
  if(!rows.length){msg('Load compounds first.');return}
  $('cfp').innerHTML=Object.entries(FPL).map(([k,l])=>`<label><input type="checkbox" value="${k}" ${rows[0].fp[k]||k==='morgan'?'checked':''}> ${l}</label>`).join('');
  $('cScaf').checked=scafDone;syncAll();cEst();fillCDb();$('cdlg').showModal();
};
const cBoxes=()=>[...$('cdlg').querySelectorAll('input[type=checkbox]:not(#cAll)')];
function syncAll(){const b=cBoxes(),n=b.filter(x=>x.checked).length,a=$('cAll');a.checked=n===b.length;a.indeterminate=n>0&&n<b.length}
$('cdlg').addEventListener('change',e=>{
  if(e.target.id==='cAll')cBoxes().forEach(x=>{x.checked=e.target.checked});
  syncAll();cEst();
});
$('cX').onclick=()=>$('cdlg').close();
let saving=false;
$('cOk').onclick=async()=>{
  const ms=[...$('cfp').querySelectorAll('input:checked')].map(i=>i.value),wantS=$('cScaf').checked,name=($('pName').value.trim()||'moltable-project').replace(/[^\w\- .]+/g,'_').slice(0,60);
  $('cdlg').close();if(saving)return;saving=true;const rs=rows;
  const dbRec=libDbs.find(d=>d.id===$('cDb').value)||null;projHandle=null;
  if(dbRec){
    if(!(await libPerm(dbRec,true))){msg('MolTable needs access to the database folder. Open Library, click Reconnect folder, then save again.');saving=false;return}
    if(window.showSaveFilePicker){try{projHandle=await window.showSaveFilePicker({suggestedName:name+'.moltableproj',types:[{description:'MolTable project with database',accept:{'application/octet-stream':['.moltableproj']}}]})}catch(e){if(e&&e.name==='AbortError'){saving=false;return}}}
  }
  try{
    const n=rs.length,N=n.toLocaleString(),tasks=[];
    for(const m of ms)if(rs.some(r=>!r.fp[m]))tasks.push({k:'fp',m,label:FPL[m]+' fingerprints'});
    if(wantS&&rs.some(r=>r.scaf==null))tasks.push({k:'sc',label:'Bemis-Murcko scaffolds'});
    for(let ti=0;ti<tasks.length;ti++){
      const T=tasks[ti],st=performance.now();let t0=st;
      for(let i=0;i<n;i++){
        if(rows!==rs)return;
        if(T.k==='fp'){if(!rs[i].fp[T.m]){try{fpOf(rs[i],T.m)}catch(e){}}}
        else if(rs[i].scaf==null){try{rs[i].scaf=scafSmi(rs[i].smi)}catch(e){rs[i].scaf=''}}
        if(performance.now()-t0>40){msg('Saving project, step '+(ti+1)+' of '+tasks.length+': calculating '+T.label+' · '+(i+1).toLocaleString()+' of '+N+etaTxt(st,i+1,n));await tick();t0=performance.now()}
      }
    }
    const parts=['structures','properties ('+num.filter(c=>!['sim'].includes(c[0])).map(c=>c[1]).join(', ')+')',...ms.map(m=>FPL[m]+' fingerprints'),...(wantS?['scaffolds']:[]),...($('cView').checked?['current view settings']:[])];
    msg('Saving project: packing '+parts.join(', ')+'…');await tick();
    const o={format:'moltable',version:1,num:num.filter(c=>c[0]!=='sim'),txt,scaf:wantS,rows:rs.map(r=>{
      const v={};for(const k in r.v)if(k!=='sim'&&r.v[k]!=null)v[k]=r.v[k];
      const a={s:r.smi,n:r.name,f:r.formula,v};if(Object.keys(r.t).length)a.t=r.t;if(wantS)a.c=r.scaf||'';
      const p={};for(const m of ms)if(r.fp[m])p[m]=f2b(r.fp[m]);a.p=p;return a})};
    o.name=name;
    if($('cView').checked)o.state={q:$('q').value,sub:$('sub').value,qmode:$('qmode').value,smeth:$('smeth').value,smet:$('smet').value,thr:$('thr').value,aFp:$('aFp').value,cT:$('cT').value,dN:$('dN').value,onlySel:$('onlySel').checked,fl,sk,sd,full,cols:colSnap(),px:$('px').value,py:$('py').value,pcol:$('pcol').value,sel:[...sel],scafSel,clusSel,cards:cards.map(c=>!c.classList.contains('shut'))};
    if(clusInfo)o.clus={t:clusInfo.t,name:clusInfo.name,list:clusInfo.list.map(c=>({id:c.id,cen:c.cen.i,size:c.size}))};
    const js=JSON.stringify(o);msg('Saving project: compressing '+N+' compounds…');await tick();
    const blob=canGz?await gz(js):new Blob([js],{type:'application/json'});
    if(dbRec)await projOut(blob,name,canGz,dbRec);else{const a=document.createElement('a');a.href=URL.createObjectURL(blob);a.download=name+(canGz?'.moltable.gz':'.moltable.json');a.click();setTimeout(()=>URL.revokeObjectURL(a.href),2000);}
    msg(dbRec?'Project saved with its database "'+dbRec.name+'" ('+dbRec.n.toLocaleString()+' compounds) and the '+rs.length.toLocaleString()+' compounds in the table. Reopen it with "Open saved project".':'Project saved: '+rs.length.toLocaleString()+' compounds ('+(blob.size/1048576).toFixed(1)+' MB). Reopen it with "Open saved project" and nothing is recalculated.');
  }catch(e){msg('Could not save the file: '+(e&&e.message||e))}
  saving=false;
};
function applyState(st){
  const sv=(id,v)=>{if(v!=null&&$(id))$(id).value=v};
  sv('q',st.q);sv('sub',st.sub);sv('qmode',st.qmode);sv('smeth',st.smeth);sv('smet',st.smet);sv('thr',st.thr);sv('aFp',st.aFp);sv('cT',st.cT);sv('dN',st.dN);
  $('thv').textContent=(+$('thr').value).toFixed(2);$('simc').hidden=$('qmode').value!=='sim';syncSim();if(window.syncHl)syncHl();
  $('onlySel').checked=!!st.onlySel;updatePreview();
  fl=st.fl||{};
  $('flt').querySelectorAll('input[data-k]').forEach(i=>{const f=fl[i.dataset.k];if(f&&f[i.dataset.b]!=null)i.value=f[i.dataset.b]});
  sk=st.sk||null;sd=st.sd||1;
  full=!!st.full;$('bView').textContent=full?'Structures only':'Show all columns';colRestore(st.cols);
  sv('px',st.px);sv('py',st.py);sv('pcol',st.pcol);
  sel=new Set((st.sel||[]).filter(i=>i>=0&&i<rows.length));
  scafSel=st.scafSel||'';clusSel=st.clusSel||0;
  if(Array.isArray(st.cards))cards.forEach((c,k)=>{if(k<st.cards.length)setCard(c,!!st.cards[k])});
  baseImg=null;rng='';refresh();
}
async function openCache(f){
  try{const t=await projTail(f);if(t){await openContainer(f,t);return}}catch(e){msg('Could not open '+(f.name||'the project')+': '+(e&&e.message||e));return}
  if(!window.OCL){msg('The chemistry library did not load. Check your connection and reload the page.');return}
  try{
    const buf=await f.arrayBuffer(),b=new Uint8Array(buf);let txt0;
    if(b[0]===0x1f&&b[1]===0x8b){if(!canGz)throw new Error('this browser cannot open compressed files');txt0=await gunz(buf)}else txt0=new TextDecoder().decode(b);
    const o=JSON.parse(txt0);
    if(o.format!=='moltable'||!Array.isArray(o.rows))throw new Error('this is not a MolTable data file');
    const out=o.rows.map((a,i)=>{
      const fpo={};if(a.p)for(const k in a.p)fpo[k]=b2f(a.p[k]);
      const r={i,smi:a.s,name:a.n||'',formula:a.f||'',x:{},v:a.v||{},t:a.t||{},fp:fpo};if(a.c!==undefined)r.scaf=a.c;r.v.sim=null;return r});
    hMark();num=o.num.map(c=>c.slice());txt=(o.txt||[]).slice();
    if(!num.some(c=>c[0]==='sim'))num.splice(BASE.length,0,['sim','Sim',2]);
    lastReport=null;
    adopt(out,'Opened project'+(o.name?' "'+o.name+'"':'')+': '+out.length.toLocaleString()+' compounds. No calculation was needed.');
    if(o.scaf){scafDone=true;listScaf()}
    if(o.clus){clusInfo={t:o.clus.t,name:o.clus.name,n:out.length,list:o.clus.list.map(c=>({id:c.id,cen:rows[c.cen],size:c.size}))};listClus()}
    if(o.state)applyState(o.state);
    if(o.name)$('pName').value=o.name;
  }catch(e){msg('Could not open '+f.name+': '+(e&&e.message||e))}
}
