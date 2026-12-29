/* MolTable: Merge columns from a second file by structure or name.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- merge a second file into the table ---------- */
function parseKeyed(t){
  const L=t.split(/\r?\n/).filter(l=>l.trim());if(L.length<2)return null;
  const d=L[0].includes('\t')?'\t':(L[0].includes(',')?',':null);if(!d)return null;
  const h=split(L[0],d).map(s=>s.trim());if(h.some(s=>/smiles/i.test(s)))return null;
  return L.slice(1).map(l=>{const c=split(l,d),x={};h.forEach((k,j)=>{if(j>0&&k)x[k]=(c[j]||'').trim()});return{smi:'',name:(c[0]||'').trim(),x}});
}
async function mergeFrom(f){
  if(!f)return;
  if(!rows.length){msg('Load compounds first, then merge a second file into them.');return}
  loadBusy=true;loadAbort=false;const rs=rows;
  try{
    const t=await readText(f);if(t==null)return;
    const items=parseKeyed(t)||(f.size>8e6?await parseBig(t,f.name):parseText(t,f.name));
    const bySmi=new Map(),byName=new Map();
    rs.forEach(r=>{bySmi.set(exactKey(r,true),r);if(r.name)byName.set(r.name.toLowerCase(),r)});
    const have=new Set([...num.map(c=>c[0]),...txt]),keys=[...new Set(items.flatMap(it=>Object.keys(it.x)))],isNum={},nm={};
    for(const k of keys){const v=items.map(it=>it.x[k]).filter(x=>x!==''&&x!=null);isNum[k]=v.length>0&&v.every(x=>isFinite(+x));let n=k;while(have.has(n))n+=' (2)';nm[k]=n;have.add(n)}
    let hit=0,t0=performance.now();const applied=[];
    for(let i=0;i<items.length;i++){
      if(loadAbort)throw new Error('cancelled');
      const it=items[i];let r=null,s=it.smi;
      if(!s&&it.mb!=null){try{s=OCL.Molecule.fromMolfile(it.mb).toSmiles()}catch(x){}}
      if(s){try{r=bySmi.get(OCL.Molecule.fromSmiles(s).toSmiles())||null}catch(x){}}
      if(!r&&it.name)r=byName.get(it.name.toLowerCase())||null;
      if(!r)continue;hit++;
      for(const k of keys){const v=it.x[k];if(v==null||v==='')continue;if(isNum[k]){r.v[nm[k]]=+v;applied.push([r,nm[k],true,+v])}else{r.t[nm[k]]=v;applied.push([r,nm[k],false,v])}}
      if(performance.now()-t0>40){msg('Merging '+f.name+' · '+(i+1).toLocaleString()+' of '+items.length.toLocaleString());await yieldUI();t0=performance.now()}
    }
    if(rows!==rs)return;
    for(const k of keys)if(isNum[k])num.push([nm[k],nm[k],2]);else txt.push(nm[k]);
    for(const r of rs)for(const k of keys)if(isNum[k]&&r.v[nm[k]]===undefined)r.v[nm[k]]=null;
    if(keys.length)hMerge(f.name,rs,keys.map(k=>({n:nm[k],num:isNum[k]})),applied);
    rebuildKeep();refresh();autosave();
    msg(hit?'Merged '+f.name+': '+hit.toLocaleString()+' of '+items.length.toLocaleString()+' entries matched compounds by structure or name; '+(rs.length-hit).toLocaleString()+' compounds got no new data. Added '+keys.length+' column'+(keys.length===1?'':'s')+'.':'Nothing in '+f.name+' matched by structure or name. Use a SMILES column, or put the compound name or ID in the first column.');
  }catch(x){msg(x&&x.message==='cancelled'?'Merge cancelled.':'Could not merge '+f.name+': '+(x&&x.message||x))}
  finally{loadBusy=false;const c=$('bCancelLoad');if(c)c.remove()}
}
$('mergeFile').addEventListener('change',e=>{const f=e.target.files[0];e.target.value='';mergeFrom(f)});
