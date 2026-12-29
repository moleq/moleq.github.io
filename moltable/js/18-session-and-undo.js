/* MolTable: Remembering the last session, undo and redo, renaming and structure edits.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- remember the last session (IndexedDB) ---------- */
const IDB={db:null,
  open(){return new Promise((res,rej)=>{if(this.db)return res(this.db);const q=indexedDB.open('moltable',1);q.onupgradeneeded=()=>q.result.createObjectStore('s');q.onsuccess=()=>{this.db=q.result;res(q.result)};q.onerror=()=>rej(q.error)})},
  async get(){const d=await this.open();return new Promise((res,rej)=>{const q=d.transaction('s').objectStore('s').get('last');q.onsuccess=()=>res(q.result);q.onerror=()=>rej(q.error)})},
  async put(v){const d=await this.open();return new Promise((res,rej)=>{const t=d.transaction('s','readwrite');t.objectStore('s').put(v,'last');t.oncomplete=()=>res();t.onerror=()=>rej(t.error)})},
  async del(){const d=await this.open();return new Promise((res,rej)=>{const t=d.transaction('s','readwrite');t.objectStore('s').delete('last');t.oncomplete=()=>res();t.onerror=()=>rej(t.error)})}};
let asT=0;
function autosave(){
  resumeSess=null;clearTimeout(asT);
  asT=setTimeout(async()=>{
    if(!rows.length||rows.length>200000||!window.indexedDB||!remember())return;
    try{await IDB.put({when:Date.now(),num:num.filter(c=>c[0]!=='sim'),txt:txt.slice(),rows:rows.map(r=>{const v={};for(const k in r.v)if(k!=='sim'&&r.v[k]!=null)v[k]=r.v[k];return{s:r.smi,n:r.name,f:r.formula,v,t:r.t}})})}catch(e){}
  },2500);
}
/* ---------- undo and redo ---------- */
const MODK=/Mac|iPhone|iPad/i.test((navigator.platform||'')+' '+(navigator.userAgent||''))?'⌘':'Ctrl';
let hToastT=0;function hToast(t){const el=$('toast');el.textContent=t;el.hidden=false;clearTimeout(hToastT);hToastT=setTimeout(()=>{el.hidden=true},2400)}
const HIST={u:[],r:[],cap:600000,max:50,busy:false,pend:null};
function hUpd(){
  const u=HIST.u[HIST.u.length-1],r=HIST.r[HIST.r.length-1],bu=$('bUndo'),br=$('bRedo');
  bu.disabled=!u;br.disabled=!r;
  bu.title=u?'Undo '+u.label+' ('+MODK+'+Z)':'Nothing to undo';
  br.title=r?'Redo '+r.label+' ('+MODK+'+Shift+Z)':'Nothing to redo';
}
function hClear(){HIST.u=[];HIST.r=[];HIST.pend=null;hUpd()}
function hPush(label,undo,redo,cost){
  if(HIST.busy)return;
  cost=cost||1;
  if(cost>HIST.cap){hClear();return}
  HIST.u.push({label,undo,redo,cost});HIST.r=[];
  let t=HIST.u.reduce((a,e)=>a+e.cost,0);
  while((HIST.u.length>HIST.max||t>HIST.cap)&&HIST.u.length>1)t-=HIST.u.shift().cost;
  hUpd();
}
async function hStep(dir){
  if(HIST.busy)return;
  if(qBusy||loadBusy){hToast('Wait for the current task to finish first');return}
  const from=dir<0?HIST.u:HIST.r,to=dir<0?HIST.r:HIST.u,e=from.pop();
  if(!e){hToast(dir<0?'Nothing to undo':'Nothing to redo');return}
  HIST.busy=true;
  try{await(dir<0?e.undo():e.redo());to.push(e);hToast((dir<0?'Undone: ':'Redone: ')+e.label)}
  catch(err){hClear();msg('Could not '+(dir<0?'undo ':'redo ')+e.label+': '+(err&&err.message||err)+'. The undo history was cleared.')}
  finally{HIST.busy=false;hUpd()}
}
$('bUndo').onclick=()=>hStep(-1);$('bRedo').onclick=()=>hStep(1);
const BKEYS=BASE.map(b=>b[0]);
function snapRow(r){const v={};for(const k of BKEYS)v[k]=r.v[k];return{r,smi:r.smi,formula:r.formula,name:r.name,orig:r.orig,v}}
function putRow(t){const r=t.r;r.smi=t.smi;r.formula=t.formula;r.name=t.name;r.orig=t.orig;Object.assign(r.v,t.v);r.fp={};gc.delete(r.i);r.scaf=undefined;r.nk=undefined;r.ik=undefined;if(r.t&&r.t.InChIKey)r.t.InChIKey=''}
function afterRows(pre){
  invalidateDerived();if(pre)pre();simTok++;subTok++;
  rebuildKeep();refresh();bgFp();updQ();autosave();
  if(!$('detail').hidden&&cur>=0&&cur<rows.length)showDetail(cur);
}
function hRec(label,before){
  const after=before.map(t=>snapRow(t.r));
  hPush(label,()=>{before.forEach(putRow);afterRows()},()=>{after.forEach(putRow);afterRows()},before.length);
}
function removeRows(gone,label,names,copies1){
  names=names||[];
  const old=rows,oldI=old.map(r=>r.i),kept=old.filter(r=>!gone.has(r)),removed=old.filter(r=>gone.has(r));
  const post=pre=>{
    gc.clear();svgc.clear();$('onlySel').checked=false;cur=-1;$('detail').hidden=true;
    afterRows(pre);if(!rows.length)table();
  };
  const toKept=()=>{rows=kept;kept.forEach((r,k)=>{r.i=k});names.forEach(n=>{n[0].name=n[2]});sel=new Set();post(copies1?()=>{for(const r of rows)r.v.copies=1}:null)};
  const toOld=()=>{rows=old;old.forEach((r,k)=>{r.i=oldI[k]});names.forEach(n=>{n[0].name=n[1]});sel=new Set(removed.map(r=>r.i));post()};
  toKept();
  hPush(label,toOld,toKept,old.length);
}
function delSelected(){
  if(qBusy||loadBusy)return;
  const gone=new Set(rows.filter(r=>sel.has(r.i)));
  if(!gone.size){msg('Select one or more compounds first, then choose Delete selected.');return}
  const n=gone.size;
  removeRows(gone,'deleting '+n.toLocaleString()+' compound'+(n===1?'':'s'));
  msg('Deleted '+n.toLocaleString()+' compound'+(n===1?'':'s')+'. '+rows.length.toLocaleString()+' remain. Press '+MODK+'+Z or Undo to bring '+(n===1?'it':'them')+' back.');
}
$('bDelSel').onclick=delSelected;
function afterName(r){refresh();autosave();if(!$('detail').hidden&&cur>=0&&rows[cur]===r)showDetail(cur)}
function setName(r,v){
  const o=r.name||'';r.name=v;
  hPush('renaming '+(o||'compound '+(r.i+1)),()=>{r.name=o;afterName(r)},()=>{r.name=v;afterName(r)},1);
  afterName(r);
}
function editName(){
  const r=rows[cur],b=$('detail').querySelector('.dh b');if(!r||!b)return;
  const inp=document.createElement('input');inp.type='text';inp.value=r.name||'';inp.setAttribute('aria-label','Compound name');
  b.replaceWith(inp);inp.focus();inp.select();
  let done=false;
  const fin=ok=>{if(done)return;done=true;const v=inp.value.trim();if(ok&&v!==(r.name||''))setName(r,v);else showDetail(cur)};
  inp.addEventListener('keydown',e=>{
    if(e.key==='Enter'){e.preventDefault();fin(true)}
    else if(e.key==='Escape'){e.preventDefault();e.stopPropagation();fin(false)}
  });
  inp.addEventListener('blur',()=>fin(true));
}
function editStructure(){
  if(cur<0||!rows[cur]||qBusy||loadBusy)return;
  edRow=rows[cur];openEd();
}
function applyStructure(r,m){
  if(!m||!m.getAllAtoms()){msg('The drawing was empty, so the structure was left unchanged.');return}
  let smi;try{smi=m.toIsomericSmiles()}catch(e){msg('That drawing could not be read as a structure. Nothing was changed.');return}
  const before=snapRow(r);
  try{r.orig=undefined;recalcRow(r,smi)}catch(e){putRow(before);msg('That drawing could not be read as a structure. Nothing was changed.');return}
  if(r.smi===before.smi){putRow(before);msg('The structure was not changed.');return}
  const after=snapRow(r);
  hPush('editing the structure of '+(r.name||'compound '+(r.i+1)),()=>{putRow(before);afterRows()},()=>{putRow(after);afterRows()},1);
  afterRows();
  msg('Structure updated and its properties recalculated. Clusters, PCA, alert results and duplicate counts were cleared because they depended on the old structure. Press '+MODK+'+Z or Undo to revert.');
}
function hMerge(fname,rs,added,applied){
  const gone=names=>{for(const n of names){delete fl[n];if(sk===n){sk=null;sd=1}}};
  hPush('merging '+fname,
    ()=>{
      for(const a of added){
        if(a.num){const j=num.findIndex(c=>c[0]===a.n);if(j>=0)num.splice(j,1);for(const r of rs)delete r.v[a.n]}
        else{const j=txt.indexOf(a.n);if(j>=0)txt.splice(j,1);for(const r of rs)delete r.t[a.n]}
      }
      gone(added.map(a=>a.n));rebuildKeep();refresh();autosave();
    },
    ()=>{
      for(const a of added){if(a.num){num.push([a.n,a.n,2]);for(const r of rs)r.v[a.n]=null}else txt.push(a.n)}
      for(const[r,n,isn,val]of applied){if(isn)r.v[n]=val;else r.t[n]=val}
      rebuildKeep();refresh();autosave();
    },applied.length+added.length);
}
function hCapture(){return{rows,num:num.map(c=>c.slice()),txt:txt.slice(),lr:lastReport}}
function hMark(){HIST.pend=hCapture()}
const adopt0=adopt;
function hRestore(st){
  num=st.num.map(c=>c.slice());txt=st.txt.slice();lastReport=st.lr;
  adopt0(st.rows,'');
  if(st.rows.length)autosave();
  else{clearTimeout(asT);resumeSess=null;try{if(window.indexedDB)IDB.del().catch(()=>{})}catch(e){}table()}
}
adopt=function(o,m){
  if(HIST.busy){HIST.pend=null;adopt0(o,m);autosave();return}
  const prev=HIST.pend||hCapture();HIST.pend=null;
  adopt0(o,m);autosave();
  const next=hCapture();
  hPush(o.length?'loading '+o.length.toLocaleString()+' compounds':'clearing the table',()=>hRestore(prev),()=>hRestore(next),Math.max(prev.rows.length,next.rows.length));
};
