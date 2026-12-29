/* MolTable: The compound Library: a large database in the browser or a chosen folder.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- Library: million-compound database in IndexedDB ---------- */
const LSRC=`self.window=self;let ok=false;for(const u of ${JSON.stringify(OCL_CORE)}){try{importScripts(u);if(self.OCL)break}catch(e){}}ok=!!self.OCL;
self.postMessage({ready:ok});
function hs(s,x){for(let i=0;i<s.length;i++)x=Math.imul(x^s.charCodeAt(i),16777619);return x|0}
self.onmessage=function(e){const it=e.data.items,n=it.length,smi=new Array(n).fill(null),pr=new Float32Array(n*7),ix=new Int32Array(n*16),h1=new Int32Array(n),h2=new Int32Array(n);
for(let k=0;k<n;k++){try{const m=it[k].mb!=null?OCL.Molecule.fromMolfile(it[k].mb):OCL.Molecule.fromSmiles(it[k].smi);if(!m.getAllAtoms())continue;
const p=new OCL.MoleculeProperties(m),s=m.toSmiles(),f=m.getMolecularFormula();
pr.set([f.relativeWeight,p.logP,p.logS,p.polarSurfaceArea,p.donorCount,p.acceptorCount,p.rotatableBondCount],k*7);ix.set(m.getIndex(),k*16);h1[k]=hs(s,-2128831035);h2[k]=hs(s,5381);smi[k]=s}catch(x){}}
self.postMessage({smi:smi,pr:pr,ix:ix,h1:h1,h2:h2},[pr.buffer,ix.buffer,h1.buffer,h2.buffer])};`;
const LIB={db:null,
  open(){return new Promise((res,rej)=>{if(this.db)return res(this.db);const q=indexedDB.open('moltable-lib',1);q.onupgradeneeded=()=>{const d=q.result;d.createObjectStore('dbs',{keyPath:'id'});d.createObjectStore('cols');d.createObjectStore('strs')};q.onsuccess=()=>{this.db=q.result;res(q.result)};q.onerror=()=>rej(q.error)})},
  async req(st,mode,fn){const d=await this.open();return new Promise((res,rej)=>{const t=d.transaction(st,mode);let out;const r=fn(t.objectStore(st));if(r)r.onsuccess=()=>{out=r.result};t.oncomplete=()=>res(out);t.onerror=t.onabort=()=>rej(t.error||new Error('storage error'))})},
  get(st,k){return this.req(st,'readonly',s=>s.get(k))},
  put(st,k,v){return this.req(st,'readwrite',s=>k==null?s.put(v):s.put(v,k))},
  all(){return this.req('dbs','readonly',s=>s.getAll())},
  async del(id){await this.req('dbs','readwrite',s=>s.delete(id));for(const st of['cols','strs'])await this.req(st,'readwrite',s=>s.delete(IDBKeyRange.bound(id+':',id+':\uffff')))}};
/* ---------- Library in a chosen folder + databases inside project files ---------- */
const libDirs=new Map();let projHandle=null;
const fsName=(st,k)=>{const c=k.split(':')[1];return c==='keys'?'keys.bin':c+(st==='cols'?'.cols':'.strs.json')};
function fpParse(b){const n=new Int32Array(b,0,1)[0],o=4+(n+1)*4;return{n,off:new Int32Array(b,4,n+1),bits:new Int32Array(b,o,(b.byteLength-o)/4)}}
async function fsPut(dir,st,k,v){
  const h=await dir.getFileHandle(fsName(st,k),{create:true}),w=await h.createWritable();
  try{
    if(st==='cols'){if(v instanceof Float64Array)await w.write(v);else if(v.off){await w.write(new Int32Array([v.n]));await w.write(v.off);await w.write(v.bits)}else{await w.write(new Int32Array([v.n]));await w.write(v.pr);await w.write(v.ix)}}
    else await w.write(JSON.stringify(v));
  }finally{await w.close()}
}
async function fsGet(dir,st,k){
  let f;try{f=await(await dir.getFileHandle(fsName(st,k))).getFile()}catch(e){return undefined}
  if(st==='strs')return JSON.parse(await f.text());
  const b=await f.arrayBuffer();
  if(k.endsWith(':keys'))return new Float64Array(b);
  if(k.split(':')[1].startsWith('fp.'))return fpParse(b);
  const n=new Int32Array(b,0,1)[0];return{n,pr:new Float32Array(b,4,n*7),ix:new Int32Array(b,4+n*28,n*16)};
}
async function fsMeta(r){
  const h=await r.dir.getFileHandle('meta.json',{create:true}),w=await h.createWritable();
  try{await w.write(JSON.stringify({id:r.id,name:r.name,n:r.n,chunks:r.chunks,stats:r.stats,bytes:r.bytes,created:r.created,fps:r.fps||{}}))}finally{await w.close()}
}
async function libPerm(d,ask){
  if(d.loc!=='folder')return true;
  try{let p=await d.dir.queryPermission({mode:'readwrite'});if(p!=='granted'&&ask)p=await d.dir.requestPermission({mode:'readwrite'});return p==='granted'}catch(e){return false}
}
{const g=LIB.get.bind(LIB),p=LIB.put.bind(LIB);
 LIB.get=async(st,k)=>{const d=typeof k==='string'&&libDirs.get(k.split(':')[0]);return d?fsGet(d,st,k):g(st,k)};
 LIB.put=async(st,k,v)=>{const d=typeof k==='string'&&libDirs.get(k.split(':')[0]);return d?fsPut(d,st,k,v):p(st,k,v)}}
async function fillCDb(){
  try{libDbs=await LIB.all()}catch(e){return}
  for(const d of libDbs)if(d.loc==='folder')libDirs.set(d.id,d.dir);
  $('cDb').innerHTML='<option value="">None (table only)</option>'+libDbs.filter(d=>d.n).map(d=>`<option value="${d.id}">${esc(d.name)} · ${d.n.toLocaleString()} compounds · about ${((d.bytes||0)/1048576).toFixed(0)} MB</option>`).join('');
}
/* project container: [table part][database blocks][header json][footer: header offset f64, header length u32, 'MTPROJ01'] */
async function projOut(blob,name,gzd,db){
  const parts=[],sink=projHandle?await projHandle.createWritable():null;let pos=0;
  const W=async b=>{const len=b.byteLength!=null?b.byteLength:b.size;if(sink)await sink.write(b);else parts.push(b);pos+=len;return[pos-len,len]};
  const enc=new TextEncoder(),hdr={v:1,gz:gzd,name};
  try{
    hdr.table=await W(blob);
    hdr.db={name:db.name,n:db.n,chunks:db.chunks,stats:db.stats,bytes:db.bytes,created:db.created,files:[]};
    for(let c=0;c<db.chunks;c++){
      const co=await LIB.get('cols',db.id+':'+c),so=await LIB.get('strs',db.id+':'+c);
      hdr.db.files.push({c,cols:await W(new Blob([new Int32Array([co.n]),co.pr,co.ix])),strs:await W(enc.encode(JSON.stringify(so)))});
      msg('Saving project with database: block '+(c+1)+' of '+db.chunks);
      if(c%5===4)await yieldUI();
    }
    const k=await LIB.get('cols',db.id+':keys');if(k)hdr.db.keys=await W(k);
    hdr.db.fps=db.fps||{};hdr.db.fpf=[];
    for(const m of Object.keys(db.fps||{}))for(let c=0;c<db.fps[m];c++){const q=await LIB.get('cols',db.id+':fp.'+m+'.'+c);if(q)hdr.db.fpf.push({m,c,r:await W(new Blob([new Int32Array([q.n]),q.off,q.bits]))})}
    const hj=enc.encode(JSON.stringify(hdr)),ho=pos;await W(hj);
    const ft=new ArrayBuffer(20),dv=new DataView(ft);dv.setFloat64(0,ho,true);dv.setUint32(8,hj.length,true);new Uint8Array(ft).set(enc.encode('MTPROJ01'),12);await W(new Uint8Array(ft));
    if(sink)await sink.close();else dl(new Blob(parts),name+'.moltableproj');
  }catch(e){if(sink)try{await sink.abort()}catch(x){}throw e}
}
async function projTail(f){
  if(f.size<40)return null;const b=new Uint8Array(await f.slice(f.size-20).arrayBuffer());
  if(new TextDecoder().decode(b.subarray(12))!=='MTPROJ01')return null;
  const dv=new DataView(b.buffer,b.byteOffset);return{ho:dv.getFloat64(0,true),hl:dv.getUint32(8,true)};
}
async function openContainer(f,t){
  const h=JSON.parse(new TextDecoder().decode(await f.slice(t.ho,t.ho+t.hl).arrayBuffer()));
  await openCache(f.slice(h.table[0],h.table[0]+h.table[1]));
  if(!h.db)return;
  try{libDbs=await LIB.all()}catch(e){libDbs=[]}
  const id='d'+Date.now().toString(36),d=h.db,rec={id,name:d.name+(libDbs.some(x=>x.name===d.name)?' (restored)':''),n:d.n,chunks:d.chunks,stats:d.stats,bytes:d.bytes,created:d.created||Date.now(),loc:'browser',fps:d.fps||{}};
  for(const fl of d.files){
    const cb=await f.slice(fl.cols[0],fl.cols[0]+fl.cols[1]).arrayBuffer(),n=new Int32Array(cb,0,1)[0];
    await LIB.put('cols',id+':'+fl.c,{n,pr:new Float32Array(cb,4,n*7),ix:new Int32Array(cb,4+n*28,n*16)});
    await LIB.put('strs',id+':'+fl.c,JSON.parse(await f.slice(fl.strs[0],fl.strs[0]+fl.strs[1]).text()));
    msg('Restoring the project database: block '+(fl.c+1)+' of '+d.chunks);if(fl.c%5===4)await yieldUI();
  }
  for(const q of d.fpf||[]){await LIB.put('cols',id+':fp.'+q.m+'.'+q.c,fpParse(await f.slice(q.r[0],q.r[0]+q.r[1]).arrayBuffer()));if(q.c%5===4)await yieldUI()}
  if(d.keys)await LIB.put('cols',id+':keys',new Float64Array(await f.slice(d.keys[0],d.keys[0]+d.keys[1]).arrayBuffer()));
  await LIB.put('dbs',null,rec);try{libDbs=await LIB.all()}catch(e){}
  msg('Opened the project and restored its database "'+rec.name+'" ('+rec.n.toLocaleString()+' compounds) into browser storage. Find it under Library.');
}
class LPool{
  constructor(n,src){this.n=n;this.url=URL.createObjectURL(new Blob([src||LSRC],{type:'text/javascript'}));this.ws=[];this.free=[];this.q=[]}
  async init(){await Promise.all(Array.from({length:this.n},()=>new Promise((res,rej)=>{const w=new Worker(this.url),to=setTimeout(()=>rej(new Error('background workers did not start (is the chemistry library reachable?)')),15000);this.ws.push(w);w.onmessage=e=>{clearTimeout(to);if(e.data.ready){this.free.push(w);res()}else rej(new Error('chemistry library could not load in the workers'))};w.onerror=()=>{clearTimeout(to);rej(new Error('worker error'))}})))}
  run(items,msg){return new Promise(res=>{const go=w=>{w.onmessage=e=>{res(e.data);const nx=this.q.shift();nx?nx(w):this.free.push(w)};w.postMessage(msg||{items})};const w=this.free.pop();w?go(w):this.q.push(go)})}
  close(){this.ws.forEach(w=>w.terminate());URL.revokeObjectURL(this.url)}
}
async function* libEntries(f,onB){
  const dec=new TextDecoder(),rd=f.stream().getReader(),sdf=/\.sdf$/i.test(f.name);
  let buf='',got=0,hdr=null,first=true;
  const line=l=>{
    if(!l.trim()||l[0]==='#')return null;
    if(first){first=false;const d=l.includes('\t')?'\t':(l.includes(',')?',':null);if(d){const h=split(l,d).map(s=>s.trim()),si=h.findIndex(s=>/smiles/i.test(s));if(si>=0){hdr={d,si,ni:h.findIndex(s=>/^(name|id|compound|title)$/i.test(s))};return null}}}
    if(hdr){const c=split(l,hdr.d);return{smi:(c[hdr.si]||'').trim(),name:hdr.ni>=0?(c[hdr.ni]||'').trim():''}}
    const m=l.trim().match(/^(\S+)\s*(.*)$/);return m?{smi:m[1],name:m[2]}:null;
  };
  for(;;){
    const {done,value}=await rd.read();
    if(!done){got+=value.length;onB(got);buf+=dec.decode(value,{stream:true})}else buf+=dec.decode();
    if(sdf){
      let p;while((p=buf.indexOf('$$$$'))>=0){const b=buf.slice(0,p);buf=buf.slice(p+4).replace(/^\r?\n/,'');if(b.trim()){const e=sdfBlock(b);yield{mb:e.mb,name:e.name}}}
      if(done&&buf.trim()){const e=sdfBlock(buf);yield{mb:e.mb,name:e.name}}
    }else{const L=buf.split(/\r?\n/);buf=done?'':L.pop();for(const l of L){const e=line(l);if(e)yield e}}
    if(done)break;
  }
}
const popc=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0F0F0F0F,0x01010101)>>>24};
let libAbort=false,libBusy=false,libDbs=[],libRes=null,libResDb=null;
const LCH=10000;
async function libWrite(rec,b){
  const n=b.n,pr=b.pr.slice(0,n*7),ix=b.ix.slice(0,n*16),mn=[],mx=[],c=rec.chunks;
  for(let p=0;p<7;p++){let a=Infinity,z=-Infinity;for(let i=0;i<n;i++){const v=pr[i*7+p];if(v<a)a=v;if(v>z)z=v}mn.push(a);mx.push(z)}
  let by=n*92;for(let i=0;i<n;i++)by+=b.smi[i].length+b.name[i].length;
  await LIB.put('cols',rec.id+':'+c,{pr,ix,n});await LIB.put('strs',rec.id+':'+c,{smi:b.smi,name:b.name});
  rec.chunks=c+1;rec.n+=n;rec.stats.push({mn,mx});rec.bytes=(rec.bytes||0)+by;
  await LIB.put('dbs',null,rec);
  if(rec.loc==='folder')await fsMeta(rec);
}
async function libBuild(rec,files,say){
  const NW=Math.max(1,Math.min((navigator.hardwareConcurrency||4)-1,8)),BS=2000,pool=new LPool(NW);
  await pool.init();
  const seen=new Set();try{const k=await LIB.get('cols',rec.id+':keys');if(k)for(const x of k)seen.add(x)}catch(e){}
  const nb=()=>({smi:[],name:[],pr:new Float32Array(LCH*7),ix:new Int32Array(LCH*16),n:0});
  let buf=nb(),added=0,bad=0,dup=0,chain=Promise.resolve(),done0=0,got=0,t0=0;const st=performance.now(),total=files.reduce((a,f)=>a+f.size,0),inflight=new Set();
  const flush=()=>{const b=buf;buf=nb();if(b.n)chain=chain.then(()=>libWrite(rec,b))};
  const absorb=(r,nm)=>{
    for(let k=0;k<nm.length;k++){
      if(r.smi[k]==null){bad++;continue}
      const key=(r.h1[k]>>>0)*2097152+(r.h2[k]>>>11);
      if(seen.has(key)){dup++;continue}seen.add(key);
      const b=buf,n=b.n;b.smi.push(r.smi[k]);b.name.push(nm[k]);b.pr.set(r.pr.subarray(k*7,k*7+7),n*7);b.ix.set(r.ix.subarray(k*16,k*16+16),n*16);b.n++;added++;
      if(b.n>=LCH)flush();
    }
  };
  const report=()=>{const frac=(done0+got)/total;say('Building · '+added.toLocaleString()+' added, '+dup.toLocaleString()+' duplicates, '+bad.toLocaleString()+' unreadable · '+Math.round(frac*100)+'% of the file data'+etaTxt(st,Math.max(frac*1000,0),1000))};
  try{
    for(const f of files){
      if(libAbort)break;
      let batch=[],names=[];
      const sub=async()=>{
        if(!batch.length)return;const items=batch,nm=names;batch=[];names=[];
        while(inflight.size>=NW*2)await Promise.race(inflight);
        const p=pool.run(items).then(r=>{absorb(r,nm);inflight.delete(p)});inflight.add(p);
      };
      for await(const e of libEntries(f,g=>{got=g})){
        if(libAbort)break;
        batch.push(e.mb!=null?{mb:e.mb}:{smi:e.smi});names.push(e.name||'');
        if(batch.length>=BS){await sub();if(performance.now()-t0>250){report();t0=performance.now()}}
      }
      await sub();done0+=f.size;got=0;
    }
    await Promise.all(inflight);flush();await chain;
  }finally{
    pool.close();
    try{await LIB.put('cols',rec.id+':keys',Float64Array.from(seen))}catch(e){}
  }
  return{added,dup,bad};
}
function fpWorkerBody(){
  self.onmessage=function(e){
    const sm=e.data.smis,m=e.data.meth,off=new Int32Array(sm.length+1),parts=[];let tot=0;
    for(let k=0;k<sm.length;k++){let a=null;try{const mol=OCL.Molecule.fromSmiles(sm[k]);if(mol.getAllAtoms())a=FPF(mol,m)}catch(x){}if(!a)a=new Int32Array(0);parts.push(a);tot+=a.length;off[k+1]=tot}
    const bits=new Int32Array(tot);let p=0;for(const a of parts){bits.set(a,p);p+=a.length}
    self.postMessage({off,bits},[off.buffer,bits.buffer]);
  };
}
function fpWorkerSrc(){
  const head=LSRC.slice(0,LSRC.indexOf('function hs(s,x)'));
  return head+'const FPF=(function(){'+[hs,graph,morgan,pairs,paths,torsions,ringInfo,atomFeat,featDist,pharmPairs,tpPairs,fcfp,maccs,fpSet,fp].map(f=>f.toString()).join('\n')+'\nreturn fp})();\n('+fpWorkerBody.toString()+')();';
}
async function libFp(rec,meths,say){
  const NW=Math.max(1,Math.min((navigator.hardwareConcurrency||4)-1,8)),pool=new LPool(NW,fpWorkerSrc());
  await pool.init();rec.fps=rec.fps||{};let did=0;const st=performance.now();
  const todo=meths.reduce((a,m)=>a+Math.max(0,rec.chunks-(rec.fps[m]||0)),0);
  try{
    for(const m of meths){
      for(let c=rec.fps[m]||0;c<rec.chunks;c++){
        if(libAbort)return did;
        const so=await LIB.get('strs',rec.id+':'+c),n=so.smi.length,S=Math.ceil(n/NW),jobs=[];
        for(let a=0;a<n;a+=S)jobs.push(pool.run(null,{smis:so.smi.slice(a,a+S),meth:m}));
        const rs=await Promise.all(jobs);let tot=0;for(const r of rs)tot+=r.bits.length;
        const off=new Int32Array(n+1),bits=new Int32Array(tot);let oi=0,bp=0;
        for(const r of rs){const len=r.off.length-1;for(let k=1;k<=len;k++)off[oi+k]=bp+r.off[k];bits.set(r.bits,bp);oi+=len;bp+=r.bits.length}
        await LIB.put('cols',rec.id+':fp.'+m+'.'+c,{n,off,bits});
        rec.fps[m]=c+1;await LIB.put('dbs',null,rec);if(rec.loc==='folder')await fsMeta(rec);
        did++;say('Calculating '+FPL[m]+' fingerprints · block '+(c+1)+' of '+rec.chunks+' · '+did+' of '+todo+' blocks done'+etaTxt(st,did,todo));await yieldUI();
      }
    }
  }finally{pool.close()}
  return did;
}
async function libQuery(rec,q,say){
  const hits=[];let trunc=false,scanned=0;
  for(let c=0;c<rec.chunks&&!libAbort;c++){
    const s=rec.stats[c];let skip=false;
    for(const[p,lo,hi]of q.rng)if((lo!=null&&s.mx[p]<lo)||(hi!=null&&s.mn[p]>hi)){skip=true;break}
    if(skip)continue;
    const col=await LIB.get('cols',rec.id+':'+c);let cand=[];
    for(let i=0;i<col.n;i++){
      let ok=true;
      for(const[p,lo,hi]of q.rng){const v=col.pr[i*7+p];if((lo!=null&&!(v>=lo))||(hi!=null&&!(v<=hi))){ok=false;break}}
      if(!ok)continue;
      const o=i*16;let sim=null;
      if(q.subIdx){for(let j=0;j<16;j++)if((q.subIdx[j]&~col.ix[o+j])!==0){ok=false;break}if(!ok)continue}
      if(q.sim){let a=0,u=0;for(let j=0;j<16;j++){const x=col.ix[o+j],y=q.sim[j];a+=popc(x&y);u+=popc(x|y)}sim=u?a/u:0;if(sim<q.thr)continue}
      cand.push({c,i,sim,pr:Array.from(col.pr.subarray(i*7,i*7+7))});
    }
    scanned+=col.n;
    if(cand.length&&(q.text||q.S)){
      const t=await LIB.get('strs',rec.id+':'+c),keep=[];
      for(const h of cand){
        if(q.text&&!((t.name[h.i]||'').toLowerCase().includes(q.text)||t.smi[h.i].toLowerCase().includes(q.text)))continue;
        if(q.S){try{q.S.setMolecule(OCL.Molecule.fromSmiles(t.smi[h.i]));if(!q.S.isFragmentInMolecule())continue}catch(e){continue}}
        keep.push(h);
      }
      cand=keep;
    }
    for(const h of cand)hits.push(h);
    if(q.sim&&hits.length>q.limit*3){hits.sort((a,b)=>b.sim-a.sim);hits.length=q.limit;trunc=true}
    if(!q.sim&&hits.length>=q.limit){trunc=true;break}
    say(c+1,rec.chunks,hits.length);await yieldUI();
  }
  if(q.sim)hits.sort((a,b)=>b.sim-a.sim);
  if(hits.length>q.limit){hits.length=q.limit;trunc=true}
  const by=new Map();for(const h of hits){if(!by.has(h.c))by.set(h.c,[]);by.get(h.c).push(h)}
  for(const[c,hs]of by){const t=await LIB.get('strs',rec.id+':'+c);for(const h of hs){h.smi=t.smi[h.i];h.name=t.name[h.i]||''}}
  return{hits,trunc,scanned};
}

/* Library window */
(function(){
  const sel=()=>libDbs.find(d=>d.id===$('lSel').value),say=t=>{$('lBuild').textContent=t};
  const busy=b=>{libBusy=b;$('lStop').hidden=!b;['lNew','lRun','lDel','lOpenDir','lFpRun'].forEach(i=>$(i).disabled=b);$('lFiles').disabled=b};
  $('lProps').innerHTML=BASE.map((b,p)=>`<div class="fr"><span>${b[1]}</span><input type="text" data-p="${p}" data-b="0" placeholder="min" aria-label="${b[1]} minimum"><input type="text" data-p="${p}" data-b="1" placeholder="max" aria-label="${b[1]} maximum"></div>`).join('');
  $('lProps').addEventListener('input',()=>{const n=[...$('lProps').querySelectorAll('input')].filter(i=>i.value.trim()).length;$('lfsum').textContent='Property filters'+(n?' ('+n+' active)':'')});
  async function list(id){
    try{libDbs=await LIB.all()}catch(e){libDbs=[];say('Browser storage is not available here.')}
    for(const d of libDbs)if(d.loc==='folder')libDirs.set(d.id,d.dir);
    $('lSel').innerHTML=libDbs.map(d=>`<option value="${d.id}">${esc(d.name)} (${d.n.toLocaleString()})</option>`).join('')||'<option value="">No databases yet</option>';
    if(id)$('lSel').value=id;info();
  }
  $('lFpList').innerHTML=Object.entries(FPL).map(([k,l])=>`<label style="font-size:12px"><input type="checkbox" value="${k}" ${k==='morgan'?'checked':''}> ${l}</label>`).join('');
  function fpInfo(d){
    const m=d&&d.fps?Object.keys(d.fps).filter(k=>d.fps[k]>0&&FPL[k]):[];
    $('lFpInfo').textContent=!d?'':(m.length?'Stored: '+m.map(k=>FPL[k]+(d.fps[k]>=d.chunks?'':' ('+d.fps[k]+' of '+d.chunks+' blocks)')).join(', ')+'. Stored fingerprints are reused when you send results to the table and are saved in project files.':'No fingerprints stored yet. Tick the types you need and calculate them once; the table then skips recalculating them.')+(d.chunks&&m.some(k=>d.fps[k]<d.chunks)?' Add files changed the database: run Calculate / update to cover the new blocks.':'');
  }
  async function info(){
    const d=sel();fpInfo(d);let t=d?d.n.toLocaleString()+' compounds · '+d.chunks+' blocks · about '+((d.bytes||0)/1048576).toFixed(0)+' MB · created '+new Date(d.created).toLocaleDateString():'Create a database, then add SMILES, CSV or SDF files to it.';
    try{const e=await navigator.storage.estimate();t+=' · browser storage used '+(e.usage/1048576).toFixed(0)+' MB of '+(e.quota/1048576/1024).toFixed(0)+' GB'}catch(x){}
    let lk=false;if(d&&d.loc==='folder'){t+=' · stored in folder "'+d.dirName+'"';lk=!(await libPerm(d,false))}
    $('lInfo').textContent=t+(lk?' · folder access needed':'');$('lConn').hidden=!lk;$('lFiles').disabled=!d||libBusy;
  }
  $('lSel').onchange=info;
  $('bLib').onclick=()=>{$('lOut').textContent='';$('lAct').hidden=true;$('ldlg').showModal();list()};
  $('lX').onclick=()=>$('ldlg').close();
  $('lStop').onclick=()=>{libAbort=true;$('lStop').disabled=true};
  if(!window.showDirectoryPicker){$('lFolderW').hidden=true;$('lOpenDir').hidden=true}
  $('lNew').onclick=async()=>{
    const nm=$('lName').value.trim();if(!nm){say('Type a name for the new database first.');return}
    const rec={id:'d'+Date.now().toString(36),name:nm,n:0,chunks:0,stats:[],bytes:0,created:Date.now(),loc:'browser'};
    try{
      if($('lFolder').checked){
        const root=await showDirectoryPicker({mode:'readwrite'});
        rec.dirName='moltable-'+nm.replace(/[^\w\- ]+/g,'_').slice(0,40)+'-'+rec.id.slice(-4);
        rec.root=root;rec.dir=await root.getDirectoryHandle(rec.dirName,{create:true});rec.loc='folder';libDirs.set(rec.id,rec.dir);
        await fsMeta(rec);
      }
      await LIB.put('dbs',null,rec);try{navigator.storage.persist()}catch(e){}
      $('lName').value='';await list(rec.id);say('Created "'+nm+'"'+(rec.loc==='folder'?' in the folder you chose':'')+'. Now use Add files.');
    }catch(e){say(e&&e.name==='AbortError'?'Folder choice cancelled.':'Could not create the database: '+(e&&e.message||e))}
  };
  $('lConn').onclick=async()=>{const d=sel();if(d){await libPerm(d,true);info()}};
  $('lOpenDir').onclick=async()=>{
    try{
      const dir=await showDirectoryPicker({mode:'readwrite'});
      const m=JSON.parse(await(await(await dir.getFileHandle('meta.json')).getFile()).text());
      const rec=Object.assign({},m,{loc:'folder',dir,root:null,dirName:dir.name});libDirs.set(rec.id,dir);
      await LIB.put('dbs',null,rec);await list(rec.id);say('Connected the database "'+rec.name+'" ('+rec.n.toLocaleString()+' compounds) from that folder.');
    }catch(e){say(e&&e.name==='AbortError'?'Folder choice cancelled.':'That folder does not contain a MolTable database (meta.json not found).')}
  };
  $('lFiles').onchange=async e=>{
    const fs=[...e.target.files];e.target.value='';const d=sel();if(!fs.length||!d||libBusy)return;
    if(!(await libPerm(d,true))){say('Folder access is needed. Click Reconnect folder, then add the files again.');return}
    if(!window.OCL||!window.Worker){say('The chemistry library or background workers are not available.');return}
    libAbort=false;busy(true);$('lStop').disabled=false;const st=performance.now();
    try{const r=await libBuild(d,fs,say);say((libAbort?'Stopped. ':'Done. ')+r.added.toLocaleString()+' compounds added, '+r.dup.toLocaleString()+' duplicates skipped, '+r.bad.toLocaleString()+' unreadable, in '+Math.round((performance.now()-st)/1000)+' s. Total '+d.n.toLocaleString()+'.')}
    catch(x){say('Build stopped: '+(x&&x.message||x)+'. Anything already written is kept.')}
    busy(false);await list(d.id);
  };
  $('lFpRun').onclick=async()=>{
    const d=sel();if(!d||!d.n){say('Choose a database that has compounds in it first.');return}
    const ms=[...$('lFpList').querySelectorAll('input:checked')].map(i=>i.value);if(!ms.length){say('Tick at least one fingerprint type.');return}
    if(!(await libPerm(d,true))){say('Folder access is needed. Click Reconnect folder first.');return}
    if(!window.OCL||!window.Worker){say('The chemistry library or background workers are not available.');return}
    libAbort=false;busy(true);$('lStop').disabled=false;const st=performance.now();
    try{const n=await libFp(d,ms,say);say(n?(libAbort?'Stopped. ':'Done. ')+n+' block'+(n>1?'s':'')+' of fingerprints stored in '+Math.round((performance.now()-st)/1000)+' s. They are reused when you send results to the table.':(libAbort?'Stopped.':'Those fingerprints are already stored for every compound.'))}
    catch(x){say('Fingerprint calculation stopped: '+(x&&x.message||x)+'. Blocks already finished are kept.')}
    busy(false);await list(d.id);
  };
  let delT=0;
  $('lDel').onclick=async()=>{
    const d=sel();if(!d)return;
    if(!delT){$('lDel').textContent='Click again to delete';delT=setTimeout(()=>{delT=0;$('lDel').textContent='Delete'},4000);return}
    clearTimeout(delT);delT=0;$('lDel').textContent='Delete';
    try{if(d.loc==='folder'){if(d.root){await d.root.removeEntry(d.dirName,{recursive:true});say('Deleted "'+d.name+'" and its folder.')}else say('Removed "'+d.name+'" from the Library. The files in its folder were left in place.');libDirs.delete(d.id);await LIB.req('dbs','readwrite',x=>x.delete(d.id))}else{await LIB.del(d.id);say('Deleted "'+d.name+'".')}}catch(e){say('Could not delete: '+(e&&e.message||e))}
    await list();
  };
  const nv=v=>{v=v.trim();if(v==='')return null;const x=+v;return isFinite(x)?x:null};
  $('lRun').onclick=async()=>{
    const d=sel();if(!d||!d.n){$('lOut').textContent='Choose a database that has compounds in it.';return}
    if(!(await libPerm(d,true))){$('lOut').textContent='Folder access is needed. Click Reconnect folder first.';return}
    const q={rng:[],limit:+$('lLim').value||5000,text:$('lTxt').value.trim().toLowerCase()};
    for(let p=0;p<7;p++){const lo=nv($('lProps').querySelector(`[data-p="${p}"][data-b="0"]`).value),hi=nv($('lProps').querySelector(`[data-p="${p}"][data-b="1"]`).value);if(lo!=null||hi!=null)q.rng.push([p,lo,hi])}
    try{
      const s1=$('lSim').value.trim(),s2=$('lSub').value.trim();
      if(s1){q.sim=OCL.Molecule.fromSmiles(s1).getIndex();q.thr=Math.min(1,Math.max(0,nv($('lThr').value)??0.7))}
      if(s2){const f=OCL.Molecule.fromSmiles(s2);f.setFragment(true);q.subIdx=f.getIndex();q.S=new OCL.SSSearcher();q.S.setFragment(f)}
    }catch(e){$('lOut').textContent='One of the query structures is not a valid SMILES.';return}
    libAbort=false;busy(true);$('lStop').disabled=false;$('lAct').hidden=true;const st=performance.now();
    try{
      const r=await libQuery(d,q,(c,n,h)=>{$('lOut').textContent='Searching block '+c+' of '+n+' · '+h.toLocaleString()+' matches so far'});
      libRes=r.hits;libResDb=d.id;
      $('lOut').textContent=(libAbort?'Stopped early. ':'')+r.hits.length.toLocaleString()+' matching compounds'+(r.trunc?' (stopped at the limit of '+q.limit.toLocaleString()+'; narrow the query or raise the limit)':'')+' · '+(performance.now()-st<1000?Math.round(performance.now()-st)+' ms':((performance.now()-st)/1000).toFixed(1)+' s');
      $('lAct').hidden=!r.hits.length;
    }catch(x){$('lOut').textContent='Search failed: '+(x&&x.message||x)}
    busy(false);info();
  };
  $('lSend').onclick=async()=>{
    if(!libRes||!libRes.length)return;
    const d=libDbs.find(x=>x.id===libResDb),hits=libRes;
    if(d&&d.fps&&Object.keys(d.fps).some(k=>d.fps[k]>0)&&await libPerm(d,true)){
      busy(true);
      try{
        const by=new Map();for(const h of hits){if(!by.has(h.c))by.set(h.c,[]);by.get(h.c).push(h)}
        for(const m of Object.keys(d.fps)){
          if(!FPL[m]||!(d.fps[m]>0))continue;let k=0;
          for(const[c,hh]of by){
            if(c>=d.fps[m])continue;const f=await LIB.get('cols',d.id+':fp.'+m+'.'+c);if(!f)continue;
            for(const h of hh){h.fp=h.fp||{};h.fp[m]=f.bits.slice(f.off[h.i],f.off[h.i+1])}
            if(++k%20===0){$('lOut').textContent='Reading stored fingerprints…';await yieldUI()}
          }
        }
      }catch(e){for(const h of hits)delete h.fp}
      busy(false);
    }
    $('ldlg').close();
    load(hits.map(h=>({smi:h.smi,name:h.name,fp:h.fp,x:h.sim!=null?{'DB similarity':h.sim.toFixed(3)}:{}})));
  };
  $('lCsv').onclick=()=>{
    if(!libRes||!libRes.length)return;const q=s=>'"'+String(s).replace(/"/g,'""')+'"';
    const L=[['smiles','name',...BASE.map(b=>b[1]),'similarity'].map(q).join(',')];
    for(const h of libRes)L.push([h.smi,h.name,...h.pr.map(v=>+v.toPrecision(6)),h.sim==null?'':h.sim.toFixed(3)].map(q).join(','));
    dl(new Blob([L.join('\n')],{type:'text/csv'}),'moltable-library-results.csv');
  };
})();

if(!window.OCL)msg('The chemistry library did not load. Check your connection and reload the page.');
