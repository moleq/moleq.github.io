/* MolTable: Duplicates, standardisation and the quality summary.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- data quality ---------- */
function rebuildKeep(){
  const px=$('px').value,py=$('py').value,pc=$('pcol').value;
  buildUI();
  $('flt').querySelectorAll('input[data-k]').forEach(i=>{const f=fl[i.dataset.k];if(f&&f[i.dataset.b]!=null)i.value=f[i.dataset.b]});
  const keep=(id,v)=>{if([...$(id).options].some(o=>o.value===v))$(id).value=v};
  keep('px',px);keep('py',py);keep('pcol',pc);
}
function updQ(){
  $('bStdUndo').hidden=!rows.some(r=>r.orig!=null);
  $('bDupSel').hidden=$('bDupRm').hidden=!dupInfo;
}
function recalcRow(r,smi){
  const m=OCL.Molecule.fromSmiles(smi),p=new OCL.MoleculeProperties(m),f=m.getMolecularFormula();
  r.smi=m.toIsomericSmiles();r.formula=f.formula;
  Object.assign(r.v,{mw:f.relativeWeight,logp:p.logP,logs:p.logS,tpsa:p.polarSurfaceArea,hbd:p.donorCount,hba:p.acceptorCount,rot:p.rotatableBondCount});
  r.fp={};gc.delete(r.i);r.scaf=undefined;r.nk=undefined;r.ik=undefined;if(r.t&&r.t.InChIKey)r.t.InChIKey='';
}
function stdOne(smi,o){
  let m=OCL.Molecule.fromSmiles(smi);const ch={};
  if(o.frag&&smi.includes('.')){
    let best=null,bn=-1;
    for(const p of m.toIsomericSmiles().split('.')){let n=0;try{n=OCL.Molecule.fromSmiles(p).getAllAtoms()}catch(e){}if(n>bn){bn=n;best=p}}
    if(best){m=OCL.Molecule.fromSmiles(best);ch.frag=true}
  }
  if(o.neut){
    try{m.ensureHelperArrays(OCL.Molecule.cHelperNeighbours)}catch(e){}
    const na=m.getAllAtoms();
    for(let i=0;i<na;i++){
      const c=m.getAtomCharge(i);if(!c)continue;
      const z=m.getAtomicNo(i),nb=m.getConnAtoms(i);let adj=false;
      for(let k=0;k<nb;k++)if(m.getAtomCharge(m.getConnAtom(i,k))*c<0)adj=true;
      if(adj)continue;
      if(c<0&&(z===8||z===16)&&nb===1){m.setAtomCharge(i,0);ch.neut=true}
      else if(c>0&&z===7&&m.getAllHydrogens(i)>0){m.setAtomCharge(i,0);ch.neut=true}
    }
  }
  if(o.ster){const b=m.toIsomericSmiles();try{m.stripStereoInformation()}catch(e){}if(m.toIsomericSmiles()!==b)ch.ster=true}
  return{smi:m.toIsomericSmiles(),ch};
}
function invalidateDerived(){
  svgc.clear();scafDone=false;scafSel='';$('scaflist').innerHTML='';simKey='';subKey='';subHit=null;
  for(const r of rows){r.v.cluster=null;r.v.pc1=null;r.v.pc2=null;r.v.copies=null;for(const k of DPK)r.v[k]=null;if(r.t)r.t.Alerts=''}
  alertSel='';dpDone=false;$('alout').innerHTML='';$('dpout').textContent='';
  clusInfo=null;clusSel=0;listClus();dupInfo=null;
}
async function runStd(){
  if(!rows.length){msg('Load compounds first.');return}
  if(qBusy)return;
  const o={frag:$('sFrag').checked,neut:$('sNeut').checked,ster:$('sSter').checked};
  if(!o.frag&&!o.neut&&!o.ster){msg('Tick at least one standardisation step.');return}
  qBusy=true;const rs=rows,n=rs.length,st=performance.now();let t0=st,nc=0,nf=0,nn=0,ns=0,er=0;const chg=[];
  try{
    for(let i=0;i<n;i++){
      if(rows!==rs)return;
      const r=rs[i];
      try{
        const res=stdOne(r.smi,o);
        if(res.smi!==r.smi){chg.push(snapRow(r));if(r.orig==null)r.orig=r.smi;recalcRow(r,res.smi);nc++;if(res.ch.frag)nf++;if(res.ch.neut)nn++;if(res.ch.ster)ns++}
      }catch(e){er++}
      if(performance.now()-t0>40){msg('Standardising structures and recalculating their properties · '+(i+1).toLocaleString()+' of '+n.toLocaleString()+etaTxt(st,i+1,n));await tick();t0=performance.now()}
    }
    if(nc){hRec('standardising '+nc.toLocaleString()+' structures',chg);invalidateDerived();rebuildKeep();refresh();bgFp()}
    updQ();
    msg(nc?`Standardised ${nc.toLocaleString()} of ${n.toLocaleString()} compounds (${nf} salt/solvent parts removed, ${nn} neutralised, ${ns} stereo removed). Properties were recalculated. Use Undo or Revert to restore the originals.`+(er?` ${er} could not be processed.`:''):'Nothing needed changing with these settings.'+(er?` ${er} could not be processed.`:''));
  }catch(e){msg('Standardisation failed: '+(e&&e.message||e))}
  finally{qBusy=false}
}
async function revertStd(){
  if(qBusy)return;qBusy=true;const rs=rows;let k=0,t0=performance.now();const chg=[];
  try{
    for(let i=0;i<rs.length;i++){
      if(rows!==rs)return;const r=rs[i];
      if(r.orig!=null){chg.push(snapRow(r));try{recalcRow(r,r.orig)}catch(e){}r.orig=undefined;k++}
      if(performance.now()-t0>40){msg('Restoring original structures… '+(i+1)+' of '+rs.length);await tick();t0=performance.now()}
    }
    if(k)hRec('restoring '+k.toLocaleString()+' original structures',chg);
    invalidateDerived();rebuildKeep();refresh();bgFp();updQ();
    msg('Restored '+k.toLocaleString()+' original structures.');
  }catch(e){msg('Could not revert: '+(e&&e.message||e))}
  finally{qBusy=false}
}
$('bStd').onclick=runStd;$('bStdUndo').onclick=revertStd;

function exactKey(r,ig){
  if(!ig)return r.smi;
  if(r.nk===undefined){try{const m=OCL.Molecule.fromSmiles(r.smi);m.stripStereoInformation();r.nk=m.toSmiles()}catch(e){r.nk=r.smi}}
  return r.nk;
}
async function findDups(){
  if(!rows.length){msg('Load compounds first.');return}
  if(qBusy||loadBusy)return;qBusy=true;
  const mode=$('dMode').value,viaIk=mode!=='exact';
  const rs=rows,n=rs.length,ig=$('dStereo').checked,map=new Map();let R=null,bad=0,own=false;
  try{
    if(viaIk){
      loadBusy=true;own=true;loadAbort=false;
      msg(RDK.mod?'Comparing structures with RDKit…':'Downloading RDKit (about 7 MB, first use only)…');
      R=await rdkLoad();
    }
    const st=performance.now();let t0=st;
    for(let i=0;i<n;i++){
      if(rows!==rs)return;
      if(loadAbort)throw new Error('cancelled');
      const r=rs[i];let key;
      if(viaIk){
        const inc=inchiOf(R,r,mode==='ket');
        if(inc)key=ig?noStereo(inc):inc;else{bad++;key='x:'+exactKey(r,ig)}
      }else key=exactKey(r,ig);
      const g=map.get(key);if(g)g.push(r);else map.set(key,[r]);
      if(performance.now()-t0>40){msg('Looking for duplicate structures · '+(i+1).toLocaleString()+' of '+n.toLocaleString()+etaTxt(st,i+1,n));await tick();t0=performance.now()}
    }
    for(const g of map.values())for(const r of g)r.v.copies=g.length;
    const groups=[...map.values()].filter(g=>g.length>1),extra=groups.reduce((a,g)=>a+g.length-1,0);
    addCols([['copies','Copies',0]]);
    dupInfo=groups.length?{groups}:null;updQ();refresh();
    const how=[viaIk?(mode==='ket'?'tautomers merged, including keto–enol':'tautomers merged'):'',ig?'ignoring stereochemistry':''].filter(Boolean).join(', ');
    msg((groups.length?`${groups.length.toLocaleString()} duplicated structures found, ${extra.toLocaleString()} extra copies in total${how?' ('+how+')':''}. A "Copies" column was added; use the buttons below to review or remove them.`:'No duplicate structures found'+(how?' ('+how+').':'.'))+(bad?` ${bad.toLocaleString()} structure${bad===1?'':'s'} RDKit could not convert ${bad===1?'was':'were'} compared as exact structures.`:''));
  }catch(e){msg(e&&e.message==='cancelled'?'Duplicate search cancelled.':'Duplicate search failed: '+(e&&e.message||e))}
  finally{qBusy=false;if(own){loadBusy=false;const c=$('bCancelLoad');if(c)c.remove()}}
}
$('bDup').onclick=findDups;
const dupExtra=()=>dupInfo?dupInfo.groups.flatMap(g=>g.slice(1)):[];
$('bDupSel').onclick=()=>{
  const ex=dupExtra();if(!ex.length)return;
  sel=new Set(ex.map(r=>r.i));$('onlySel').checked=true;refresh();
  msg(ex.length.toLocaleString()+' extra copies selected and shown. Untick "Selected only" to see everything again.');
};
$('bDupRm').onclick=()=>{
  if(qBusy||loadBusy)return;
  const ex=dupExtra();if(!ex.length)return;
  const names=[];
  if($('dMerge').checked)for(const g of dupInfo.groups){const j=[...new Set(g.map(r=>r.name).filter(Boolean))].join(' | ');if(j!==g[0].name)names.push([g[0],g[0].name,j])}
  removeRows(new Set(ex),'removing '+ex.length.toLocaleString()+' extra copies',names,true);
  msg('Removed '+ex.length.toLocaleString()+' extra copies. '+rows.length.toLocaleString()+' compounds remain. Press '+MODK+'+Z or Undo to bring them back.');
};

/* quality summary and import report */
let qChecks=[];
function qOpen(title,html,csv){
  $('qtitle').textContent=title;$('qbody').innerHTML=html;$('qCsv').hidden=!csv;$('qCsv').onclick=csv||null;$('qdlg').showModal();
}
$('qX').onclick=()=>$('qdlg').close();
const OKEL=new Set(['C','H','N','O','S','P','F','Cl','Br','I']);
function unusual(f){return(String(f||'').match(/[A-Z][a-z]?/g)||[]).some(e=>!OKEL.has(e))}
$('bQual').onclick=()=>{
  if(!rows.length){msg('Load compounds first.');return}
  qChecks=[
    ['Several components (salts, solvents, mixtures)',r=>r.smi.includes('.')],
    ['Charged atoms',r=>/\[[^\]]*[+-]/.test(r.smi)],
    ['Unusual elements (metals, boron, silicon, …)',r=>unusual(r.formula)],
    ['Very small (MW below 100)',r=>r.v.mw!=null&&r.v.mw<100],
    ['Very large (MW above 900)',r=>r.v.mw!=null&&r.v.mw>900],
    ['No name',r=>!r.name]
  ];
  if(rows.some(r=>r.v.copies!=null))qChecks.push(['Duplicate structures',r=>r.v.copies>1]);
  const N=rows.length;
  $('qtitle').textContent='';
  qOpen('Quality summary: '+N.toLocaleString()+' compounds',
    '<table class="st l"><thead><tr><th>Check</th><th>Compounds</th><th>Share</th><th></th></tr></thead><tbody>'+
    qChecks.map((c,i)=>{const k=rows.filter(c[1]).length;return `<tr><td>${esc(c[0])}</td><td>${k.toLocaleString()}</td><td>${(100*k/N).toFixed(1)}%</td><td>${k?`<button data-ci="${i}">Show</button>`:''}</td></tr>`}).join('')+'</tbody></table>'+
    '<p class="hint">"Show" selects those compounds and shows only them in the table.</p>',null);
};
$('qbody').addEventListener('click',e=>{
  const b=e.target.closest('button[data-ci]');if(!b)return;
  const c=qChecks[+b.dataset.ci];sel=new Set(rows.filter(c[1]).map(r=>r.i));$('onlySel').checked=true;$('qdlg').close();refresh();
  msg('Showing '+sel.size.toLocaleString()+' compounds: '+c[0].toLowerCase()+'.');
});
$('bRep').onclick=()=>{
  if(!lastReport){msg('No import report is available. It is only created when compounds are loaded from a file or pasted text, not when a saved project is opened.');return}
  const f=lastReport.fails,T=lastReport.total;
  if(!f.length){qOpen('Import report','<p>All '+T.toLocaleString()+' entries were read successfully.</p>',null);return}
  const q=s=>'"'+String(s).replace(/"/g,'""')+'"';
  qOpen(`Import report: ${f.length.toLocaleString()} of ${T.toLocaleString()} entries skipped`,
    '<table class="st l"><thead><tr><th>#</th><th>Name</th><th>Structure</th><th>Reason</th></tr></thead><tbody>'+
    f.slice(0,500).map(x=>`<tr><td>${x.n}</td><td>${esc(x.name)}</td><td style="max-width:260px;overflow:hidden;text-overflow:ellipsis" title="${esc(x.smi)}">${esc(x.smi)}</td><td>${esc(x.why)}</td></tr>`).join('')+'</tbody></table>'+
    (f.length>500?`<p class="hint">Showing the first 500. The CSV has all ${f.length.toLocaleString()}.</p>`:''),
    ()=>{const ls=['entry,name,structure,reason'].concat(f.map(x=>[x.n,q(x.name),q(x.smi),q(x.why)].join(',')));
      const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([ls.join('\n')],{type:'text/csv'}));a.download='moltable-import-report.csv';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000)});
};
