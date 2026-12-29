/* MolTable: R-group decomposition.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- R-group decomposition ---------- */
let rgOut=null;
function rgMatches(cg,g,cap){
  const order=[],par=[],seen=new Set();
  for(let s=0;s<cg.n;s++)if(!seen.has(s)){seen.add(s);order.push(s);par[s]=-1;for(let h=order.length-1;h<order.length;h++)for(const[j]of cg.adj[order[h]])if(!seen.has(j)){seen.add(j);order.push(j);par[j]=order[h]}}
  const cm=new Array(cg.n).fill(-1),used=new Set(),res=[];
  const bt=(d)=>{
    if(res.length>=cap)return;if(d===order.length){res.push(cm.slice());return}
    const k=order[d],cand=par[k]>=0?g.adj[cm[par[k]]].map(a=>a[0]):[...Array(g.n).keys()];
    for(const c of cand){
      if(used.has(c)||g.z[c]!==cg.z[k]||g.ar[c]!==cg.ar[k])continue;
      let ok=true;for(const[j,t]of cg.adj[k])if(cm[j]>=0&&!g.adj[c].some(a=>a[0]===cm[j]&&a[1]===t)){ok=false;break}
      if(!ok)continue;cm[k]=c;used.add(c);bt(d+1);used.delete(c);cm[k]=-1;
    }
  };bt(0);return res;
}
function rgSplit(g,cm){
  const core=new Map(cm.map((a,k)=>[a,k])),seen=new Set(),out=[];
  for(let s=0;s<g.n;s++){
    if(core.has(s)||seen.has(s)||g.z[s]===1)continue;
    const comp=[s],at=new Set();seen.add(s);
    for(let h=0;h<comp.length;h++)for(const[j]of g.adj[comp[h]]){if(core.has(j))at.add(core.get(j));else if(!seen.has(j)){seen.add(j);comp.push(j)}}
    if(at.size)out.push({comp,at:[...at].sort((a,b)=>a-b)});
  }
  return out;
}
function rgBest(cg,g,ms){
  let best=null,bv=null;
  for(const cm of ms){const v=cm.map(a=>g.adj[a].some(([j])=>!cm.includes(j)&&g.z[j]!==1)?1:0);
    if(!bv||v.join('')>bv.join('')){bv=v;best=cm}}
  return best;
}
async function rgRun(){
  const cs=$('rgCore').value.trim(),inf=$('rgInfo');
  let cg;try{cg=graph(OCL.Molecule.fromSmiles(cs));if(!cg.n)throw 0}catch(e){inf.textContent='The core SMILES is not valid.';return}
  const rs=view.slice(),hits=[];let t0=performance.now();
  for(let i=0;i<rs.length;i++){
    try{const m=OCL.Molecule.fromSmiles(rs[i].smi),g=graph(m),ms=rgMatches(cg,g,24);
      if(ms.length){const cm=rgBest(cg,g,ms);hits.push({r:rs[i],cm,sp:rgSplit(g,cm)})}}catch(e){}
    if(performance.now()-t0>40){inf.textContent='Matching core… '+i+' of '+rs.length;await tick();t0=performance.now()}
  }
  const ks=[...new Set(hits.flatMap(h=>h.sp.flatMap(s=>s.at)))].sort((a,b)=>a-b),rn=new Map(ks.map((k,i)=>[k,i+1]));
  const cols=new Map();
  for(const h of hits){
    const m0=OCL.Molecule.fromSmiles(h.r.smi);h.R={};
    for(const s of h.sp){
      const c=m0.getCompactCopy(),keep=new Set(s.comp),ats=s.at.map(k=>h.cm[k]);ats.forEach(a=>keep.add(a));
      for(const a of ats){c.setAtomicNo(a,0);const lab='R'+rn.get(h.cm.indexOf(a));c.setAtomCustomLabel(a,lab)}
      for(let b=0;b<c.getAllBonds();b++)if(ats.includes(c.getBondAtom(0,b))&&ats.includes(c.getBondAtom(1,b)))c.markBondForDeletion(b);
      for(let a=c.getAllAtoms()-1;a>=0;a--)if(!keep.has(a))c.markAtomForDeletion(a);
      c.deleteMarkedAtomsAndBonds();
      const key=s.at.map(k=>'R'+rn.get(k)).join('+');cols.set(key,(cols.get(key)||0)+1);
      h.R[key]=h.R[key]?h.R[key]+'.'+c.toSmiles():c.toSmiles();
    }
  }
  const keys=[...cols.keys()].sort((a,b)=>a.localeCompare(b,undefined,{numeric:true}));
  rgOut={hits,keys,cs};
  inf.textContent=hits.length.toLocaleString()+' of '+rs.length.toLocaleString()+' compounds contain the core and have '+keys.length+' R-group position'+(keys.length===1?'':'s')+'.';
  const sv=(s,w,h)=>{try{return cropSvg(OCL.Molecule.fromSmiles(s).toSVG(w,h),4,w,h,1.4)}catch(e){return esc(s)}};
  $('rgFreq').innerHTML=keys.map(k=>{
    const f=new Map();for(const h of hits)if(h.R[k])f.set(h.R[k],(f.get(h.R[k])||0)+1);
    const top=[...f].sort((a,b)=>b[1]-a[1]).slice(0,6);
    return `<div style="margin:4px 0"><b>${k}</b> · ${f.size} distinct · `+top.map(([s,n])=>`<button class="rgf" data-k="${k}" data-s="${esc(s)}" title="Select these compounds">${esc(s)} ×${n}</button>`).join(' ')+'</div>';
  }).join('');
  $('rgTab').innerHTML='<table style="border-collapse:collapse;width:100%"><thead><tr><th>Structure</th><th>Name</th>'+keys.map(k=>`<th>${k}</th>`).join('')+'</tr></thead><tbody>'+
    hits.slice(0,300).map(h=>`<tr style="border-top:1px solid var(--ln)"><td>${sv(h.r.smi,110,76)}</td><td>${esc(h.r.name||'')}</td>`+keys.map(k=>`<td>${h.R[k]?sv(h.R[k],90,64):''}</td>`).join('')+'</tr>').join('')+'</tbody></table>'+(hits.length>300?`<p style="font-size:12px">Showing 300 of ${hits.length}. Export CSV for all.</p>`:'');
  $('rgCsv').disabled=!hits.length;
}
$('bRg').onclick=()=>{const q=$('sub').value.trim();if(q&&!$('rgCore').value)$('rgCore').value=q;$('rgdlg').showModal()};
$('rgQ').onclick=()=>{$('rgCore').value=$('sub').value.trim()};
$('rgS').onclick=()=>{const i=[...sel][0],r=rows[i];if(r)try{$('rgCore').value=scafSmi(r.smi)||''}catch(e){}};
$('rgGo').onclick=rgRun;$('rgX').onclick=()=>$('rgdlg').close();
$('rgCore').addEventListener('keydown',e=>{if(e.key==='Enter')rgRun()});
$('rgFreq').addEventListener('click',e=>{
  const b=e.target.closest('.rgf');if(!b||!rgOut)return;
  for(const h of rgOut.hits)if(h.R[b.dataset.k]===b.dataset.s)sel.add(h.r.i);
  $('onlySel').checked=true;refresh();$('rgdlg').close();
});
$('rgCsv').onclick=()=>{
  const q=v=>'"'+String(v==null?'':v).replace(/"/g,'""')+'"',L=[['Name','SMILES','Core',...rgOut.keys].map(q).join(',')];
  for(const h of rgOut.hits)L.push([h.r.name||'',h.r.smi,rgOut.cs,...rgOut.keys.map(k=>h.R[k]||'')].map(q).join(','));
  const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([L.join('\n')],{type:'text/csv'}));a.download='r-groups.csv';a.click();
};
