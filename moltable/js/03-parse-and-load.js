/* MolTable: Reading SMILES/CSV/SDF text, calculating properties (also in background workers) and loading compounds.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- parsing ---------- */
function split(l,d){const o=[];let c='',q=false;for(const ch of l){if(ch=='"')q=!q;else if(ch==d&&!q){o.push(c);c=''}else c+=ch}o.push(c);return o}
function sdfBlock(b){
  const x={},re=/^>.*?<([^>]+)>.*\r?\n(.*)/gm;let m;
  while((m=re.exec(b)))x[m[1]]=m[2].trim();
  return{mb:b.split(/\r?\n>/)[0],name:(b.split(/\r?\n/)[0]||'').trim(),x,smi:''};
}
function parseSDF(t){return t.split(/\$\$\$\$\r?\n?/).filter(b=>b.trim()).map(sdfBlock)}
function parseText(t,fname){
  if(/\$\$\$\$/.test(t)||/\.sdf$/i.test(fname||''))return parseSDF(t);
  const L=t.split(/\r?\n/).filter(l=>l.trim()&&!l.startsWith('#'));
  if(!L.length)return[];
  const d=L[0].includes('\t')?'\t':(L[0].includes(',')?',':null);
  if(d){
    const h=split(L[0],d).map(s=>s.trim()),si=h.findIndex(s=>/smiles/i.test(s));
    if(si>=0){
      const ni=h.findIndex(s=>/^(name|id|compound|title)$/i.test(s));
      return L.slice(1).map(l=>{
        const c=split(l,d),x={};
        h.forEach((k,j)=>{if(j!==si&&j!==ni&&k)x[k]=(c[j]||'').trim()});
        return{smi:(c[si]||'').trim(),name:ni>=0?(c[ni]||'').trim():'',x};
      });
    }
  }
  return L.map(l=>{const m=l.trim().match(/^(\S+)\s*(.*)$/);return{smi:m[1],name:m[2],x:{}}});
}

/* ---------- loading and calculation ---------- */
/* Where the chemistry library for background workers comes from: the lib folder first, then the web */
const OCL_CORE=[new URL('lib/openchemlib-core.js',document.baseURI).href,'https://cdn.jsdelivr.net/npm/openchemlib@7.5.0/dist/openchemlib-core.js'];
const WSRC=`self.window=self;let ok=false;
for(const u of ${JSON.stringify(OCL_CORE)}){try{importScripts(u);if(self.OCL)break}catch(e){}}ok=!!self.OCL;
self.postMessage({ready:ok});
self.onmessage=function(e){
  const out=e.data.items.map(function(s){
    try{const m=OCL.Molecule.fromSmiles(s);if(!m.getAllAtoms())return null;
      const p=new OCL.MoleculeProperties(m),f=m.getMolecularFormula();
      return[m.toIsomericSmiles(),f.formula,f.relativeWeight,p.logP,p.logS,p.polarSurfaceArea,p.donorCount,p.acceptorCount,p.rotatableBondCount]}
    catch(x){return null}});
  self.postMessage({out:out});
};`;
async function viaWorkers(strs,progress){
  const n=Math.max(1,Math.min((navigator.hardwareConcurrency||4)-1,6)),ws=[];
  let url;
  try{
    url=URL.createObjectURL(new Blob([WSRC],{type:'text/javascript'}));
    await Promise.all(Array.from({length:n},()=>new Promise((res,rej)=>{
      const w=new Worker(url),to=setTimeout(()=>rej(new Error('timeout')),12000);
      ws.push(w);
      w.onmessage=e=>{clearTimeout(to);e.data.ready?res():rej(new Error('no library'))};
      w.onerror=()=>{clearTimeout(to);rej(new Error('worker error'))};
    })));
  }catch(e){ws.forEach(w=>w.terminate());if(url)URL.revokeObjectURL(url);return null}
  const out=new Array(strs.length),CH=500;let next=0,done=0;
  await Promise.all(ws.map(w=>new Promise(res=>{
    const go=()=>{
      if(next>=strs.length||loadAbort){res();return}
      const st=next;next+=CH;
      w.onmessage=e=>{const o=e.data.out;for(let k=0;k<o.length;k++)out[st+k]=o[k];done+=o.length;progress(done);go()};
      w.postMessage({items:strs.slice(st,st+CH)});
    };
    w.onerror=()=>res();go();
  })));
  ws.forEach(w=>w.terminate());URL.revokeObjectURL(url);
  return out;
}
async function load(items){
  const own=!loadBusy;if(own){loadBusy=true;loadAbort=false}
  try{await load0(items)}
  catch(e){if(e&&e.message==='cancelled')msg('Loading cancelled.');else throw e}
  finally{if(own){loadBusy=false;const c=$('bCancelLoad');if(c)c.remove()}}
}
async function load0(items){
  if(!window.OCL){msg('The chemistry library did not load. Check your connection and reload the page.');return}
  const out=[],fails=[];let bad=0,pre=null;
  if(items.length>=3000&&window.Worker){
    msg('Starting background workers…');
    try{pre=await viaWorkers(items.map(it=>it.mb==null?it.smi:''),n=>msg('Calculating properties in background workers · '+n.toLocaleString()+' of '+items.length.toLocaleString()))}catch(e){pre=null}
  }
  let t0=performance.now();const st=t0;
  for(let i=0;i<items.length;i++){
    const it=items[i];
    try{
      let a=(pre&&it.mb==null)?pre[i]:undefined;
      if(a===null)throw 0;
      if(a===undefined){
        const m=it.mb!=null?OCL.Molecule.fromMolfile(it.mb):OCL.Molecule.fromSmiles(it.smi);
        if(!m.getAllAtoms())throw 0;
        const p=new OCL.MoleculeProperties(m),f=m.getMolecularFormula();
        a=[m.toIsomericSmiles(),f.formula,f.relativeWeight,p.logP,p.logS,p.polarSurfaceArea,p.donorCount,p.acceptorCount,p.rotatableBondCount];
      }
      out.push({i:out.length,smi:a[0],name:it.name||'',formula:a[1],x:it.x||{},v:{mw:a[2],logp:a[3],logs:a[4],tpsa:a[5],hbd:a[6],hba:a[7],rot:a[8]},t:{},fp:it.fp||{}});
    }catch(e){bad++;fails.push({n:i+1,name:it.name||'',smi:it.mb!=null?'(structure block in SDF file)':(it.smi||''),why:(e&&e.message)||'Empty or unreadable structure'})}
    if(loadAbort)throw new Error('cancelled');
    if(performance.now()-t0>40){msg('Calculating properties (MW, logP, logS, TPSA, H-bond donors/acceptors, rotatable bonds) · '+(i+1).toLocaleString()+' of '+items.length.toLocaleString()+etaTxt(st,i+1,items.length));await new Promise(r=>setTimeout(r));t0=performance.now()}
  }
  const keys=[...new Set(out.flatMap(r=>Object.keys(r.x)))];
  hMark();num=BASE.map(b=>b.slice());txt=[];
  for(const k of keys){
    const vals=out.map(r=>r.x[k]).filter(v=>v!==''&&v!=null);
    if(vals.length&&vals.every(v=>isFinite(+v)))num.push([k,k,2]);else if(txt.length<4)txt.push(k);
  }
  for(const r of out){for(const [k] of num.slice(BASE.length)){const v=r.x[k];r.v[k]=(v===''||v==null)?null:+v}for(const k of txt)r.t[k]=r.x[k]||''}
  num.splice(BASE.length,0,['sim','Sim',2]);for(const r of out)r.v.sim=null;
  lastReport={total:items.length,fails};
  adopt(out,bad?bad+' of '+items.length+' entries could not be read and were skipped. See Data quality, Import report.':'');
}
function adopt(out,m){
  rows=out;alertSel='';dpDone=false;if($('alout')){$('alout').innerHTML='';$('dpout').textContent=''}svgc.clear();gc.clear();sel=new Set();colReset();fl={};subKey='';simKey='';simBusy=false;simTok++;subTok++;subHit=null;sk=null;page=0;scafDone=false;scafSel='';$('scaflist').innerHTML='';clusSel=0;clusInfo=null;$('clusout').innerHTML='';$('bCen').hidden=true;$('bClusClr').hidden=true;cur=-1;$('detail').hidden=true;
  $('q').value='';$('sub').value='';$('onlySel').checked=false;updatePreview();
  msg(m||'');
  dupInfo=null;buildUI();refresh();bgFp();updQ();
}
let bgTok=0;
async function bgFp(){
  const tok=++bgTok,rs=rows,meth='morgan';
  await new Promise(r=>setTimeout(r,50));
  let t0=performance.now();const st=t0;
  for(let i=0;i<rs.length;i++){
    if(tok!==bgTok||rows!==rs)return;
    if(!rs[i].fp[meth]){try{fpOf(rs[i],meth)}catch(e){}}
    if(performance.now()-t0>25){$('bgst').textContent='Precomputing '+FPL[meth]+' fingerprints (used by similarity search and clustering)… '+Math.round(i/rs.length*100)+'%'+etaTxt(st,i,rs.length);await new Promise(r=>setTimeout(r,25));t0=performance.now()}
  }
  if(tok===bgTok)$('bgst').textContent='';
}
