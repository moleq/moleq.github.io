/* MolTable: Loading RDKit (local copy first) for InChI and InChIKey.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- RDKit.js: InChI, InChIKey and tautomer-aware keys ---------- */
const RDK={ver:'2026.9.3',bases:[new URL('lib/rdkit/',document.baseURI).href,'https://cdn.jsdelivr.net/npm/@rdkit/rdkit@2026.9.3/dist/'],base:'',mod:null,p:null};
function rdkLoad(){
  if(RDK.mod)return Promise.resolve(RDK.mod);
  if(RDK.p)return RDK.p;
  const get=src=>new Promise((res,rej)=>{const t=document.createElement('script');t.src=src;t.onload=res;t.onerror=()=>{t.remove();rej(new Error('missing'))};document.head.appendChild(t)});
  const start=()=>{
    if(typeof initRDKitModule!=='function')return Promise.reject(new Error('RDKit did not load.'));
    return initRDKitModule({locateFile:f=>RDK.base+f}).then(m=>{RDK.mod=m;return m},e=>{throw new Error('RDKit could not start: '+(e&&e.message||e))});
  };
  RDK.p=(async()=>{
    let last=null;
    for(const b of RDK.bases){            /* the lib folder first, then the web */
      RDK.base=b;
      try{if(typeof initRDKitModule!=='function')await get(b+'RDKit_minimal.js');return await start()}
      catch(e){last=e;try{delete window.initRDKitModule}catch(x){window.initRDKitModule=undefined}}
    }
    throw new Error('RDKit could not be loaded from the lib folder or from the web. Check that lib/rdkit is next to index.html, or go online and try again.'+(last&&last.message?' ('+last.message+')':''));
  })().catch(e=>{RDK.p=null;throw e});
  return RDK.p;
}
function inchiOf(R,r,ket){
  const k=ket?'k':'s';if(!r.ik)r.ik={};
  if(r.ik[k]===undefined){
    let m=null,v=null;
    try{m=R.get_mol(r.smi);if(m){v=ket?m.get_inchi('-KET -15T'):m.get_inchi();if(!v)v=null}}catch(e){v=null}
    finally{if(m)m.delete()}
    r.ik[k]=v;
  }
  return r.ik[k];
}
const noStereo=inc=>inc.split('/').filter(p=>!/^[btms]/.test(p)).join('/');
async function calcInchiKeys(){
  if(!rows.length){msg('Load compounds first.');return}
  if(qBusy||loadBusy)return;
  qBusy=true;loadBusy=true;loadAbort=false;
  const rs=rows,n=rs.length;let bad=0,done=0;
  try{
    msg(RDK.mod?'Calculating InChIKeys…':'Downloading RDKit (about 7 MB, first use only)…');
    const R=await rdkLoad();
    if(!txt.includes('InChIKey'))txt.push('InChIKey');
    const st=performance.now();let t0=st;
    for(let i=0;i<n;i++){
      if(rows!==rs)return;
      if(loadAbort)throw new Error('cancelled');
      const r=rs[i],inc=inchiOf(R,r,false);let key='';
      if(inc){try{key=R.get_inchikey_for_inchi(inc)||''}catch(e){key=''}}
      r.t.InChIKey=key;if(key)done++;else bad++;
      if(performance.now()-t0>40){msg('Calculating InChIKeys · '+(i+1).toLocaleString()+' of '+n.toLocaleString()+etaTxt(st,i+1,n));await tick();t0=performance.now()}
    }
    rebuildKeep();refresh();autosave();
    msg('Added standard InChIKeys for '+done.toLocaleString()+' of '+n.toLocaleString()+' compounds'+(bad?'; '+bad.toLocaleString()+' could not be converted and were left blank':'')+'. The search box also matches InChIKeys.'+(full?'':' Choose Show all columns to see the new column.'));
  }catch(e){
    if(e&&e.message==='cancelled'){rebuildKeep();refresh();autosave();msg('InChIKey calculation cancelled. '+done.toLocaleString()+' compounds have keys so far.')}
    else msg('Could not calculate InChIKeys: '+(e&&e.message||e));
  }
  finally{qBusy=false;loadBusy=false;const c=$('bCancelLoad');if(c)c.remove()}
}
$('bIk').onclick=calcInchiKeys;
const DMH={exact:'Fast. Compares canonical structures exactly.',inchi:'Merges common tautomers such as amide and imidic acid, or pyridone and hydroxypyridine. Uses RDKit, downloaded on first use.',ket:'Also merges keto–enol and 1,5 tautomers. This is broader, so review the matches before removing anything.'};
$('dMode').onchange=()=>{$('dModeH').textContent=DMH[$('dMode').value]};$('dModeH').textContent=DMH.exact;
