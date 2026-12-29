/* MolTable: SAR workflow: activity columns, cliffs, matrix, matched molecular pairs.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- SAR workflow: activity columns, cliffs, matrix ---------- */
const sarSv=(s,w,h)=>{s=s.replace(/\[\?\]/g,'*');try{return cropSvg(OCL.Molecule.fromSmiles(s).toSVG(w,h),4,w,h,1.4)}catch(e){return esc(s)}};
function sarOpen(){
  if(!rows.length){msg('Load compounds first.');return}
  const o=num.map(c=>`<option value="${esc(c[0])}">${esc(c[1])}</option>`).join('');
  $('sarC').innerHTML=o;$('sarV').innerHTML=o;if(num.some(c=>c[0]==='pact'))$('sarV').value='pact';
  const k=(rgOut?rgOut.keys:[]).map(x=>`<option>${x}</option>`).join('');$('sarA').innerHTML=k;$('sarB').innerHTML=k;
  if(rgOut&&rgOut.keys.length>1)$('sarB').selectedIndex=1;
  $('sardlg').showModal();
}
function sarCalc(){
  const c=$('sarC').value,u=$('sarU').value;let n=0;
  for(const r of rows){
    const x=r.v[c];if(x==null||!isFinite(x)||(u!=='p'&&x<=0))continue;
    const p=u==='p'?x:-Math.log10(x*+u);
    if(r.hac==null){const m=OCL.Molecule.fromSmiles(r.smi);let h=0;for(let i=0;i<m.getAllAtoms();i++)if(m.getAtomicNo(i)>1)h++;r.hac=h}
    r.v.pact=p;r.v.le=r.hac?1.37*p/r.hac:null;r.v.lle=r.v.logp!=null?p-r.v.logp:null;n++;
  }
  addCols([['pact','pActivity',2],['le','LE',2],['lle','LLE',2]]);refresh();
  $('sarI').textContent=n.toLocaleString()+' of '+rows.length.toLocaleString()+' compounds have a valid activity. New columns: pActivity, LE (kcal/mol per heavy atom), LLE (pActivity − logP).';
}
async function sarCliffs(){
  const rs=view.filter(r=>r.v.pact!=null),ms=+$('sarS').value,md=+$('sarD').value;
  if(rs.length<2){$('sarI').textContent='Calculate pActivity first (step 1).';return}
  const set=rs.slice(0,3000),F=await prepFps(set,'morgan','Activity cliffs'),out=[];
  for(let i=0;i<set.length;i++){
    for(let j=i+1;j<set.length;j++){
      const d=Math.abs(set[i].v.pact-set[j].v.pact);if(d<md)continue;
      const s=tani(F[i],F[j],'tani');if(s>=ms)out.push({a:set[i],b:set[j],s,d,sali:d/(1.001-s)});
    }
    if(i%100===0)await tick();
  }
  msg('');out.sort((x,y)=>y.sali-x.sali);sarLast={f:'activity-cliffs.csv',h:['Name A','SMILES A','Name B','SMILES B','Similarity','pActivity A','pActivity B','SALI'],r:out.map(o=>[o.a.name||'',o.a.smi,o.b.name||'',o.b.smi,o.s.toFixed(3),o.a.v.pact.toFixed(3),o.b.v.pact.toFixed(3),o.sali.toFixed(2)])};
  $('sarI').textContent=out.length.toLocaleString()+' cliff pair'+(out.length===1?'':'s')+(rs.length>3000?' (first 3,000 compounds only)':'')+'. Ranked by SALI. Click a pair to select both compounds.';
  $('sarO').innerHTML='<table style="border-collapse:collapse;width:100%"><thead><tr><th>Compound A</th><th>Compound B</th><th>Similarity</th><th>pAct A → B</th><th>SALI</th></tr></thead><tbody>'+
   out.slice(0,150).map((o,i)=>`<tr data-p="${i}" style="border-top:1px solid var(--ln);cursor:pointer;text-align:center"><td>${sarSv(o.a.smi,120,84)}<div>${esc(o.a.name||'')}</div></td><td>${sarSv(o.b.smi,120,84)}<div>${esc(o.b.name||'')}</div></td><td>${o.s.toFixed(2)}</td><td>${o.a.v.pact.toFixed(2)} → ${o.b.v.pact.toFixed(2)}</td><td><b>${o.sali.toFixed(1)}</b></td></tr>`).join('')+'</tbody></table>';
  $('sarO')._p=out;$('sarO')._m=null;
}
function sarMatrix(){
  if(!rgOut){$('sarI').textContent='Run an R-group decomposition first (Analyze → R-group decomposition).';return}
  const A=$('sarA').value,B=$('sarB').value,V=$('sarV').value;if(!A||!B||A===B){$('sarI').textContent='Choose two different R positions.';return}
  const top=k=>{const f=new Map();for(const h of rgOut.hits)if(h.R[k])f.set(h.R[k],(f.get(h.R[k])||0)+1);return[...f].sort((a,b)=>b[1]-a[1]).slice(0,10).map(x=>x[0])};
  const ra=top(A),cb=top(B),cell=new Map();let lo=1/0,hi=-1/0;
  for(const h of rgOut.hits){const x=h.r.v[V];if(x==null||!isFinite(x)||!ra.includes(h.R[A])||!cb.includes(h.R[B]))continue;
    const k=ra.indexOf(h.R[A])+'|'+cb.indexOf(h.R[B]);(cell.get(k)||cell.set(k,[]).get(k)).push(x)}
  const mean=new Map([...cell].map(([k,a])=>[k,a.reduce((x,y)=>x+y,0)/a.length]));
  for(const v of mean.values()){lo=Math.min(lo,v);hi=Math.max(hi,v)}
  sarLast={f:'sar-matrix.csv',h:[A+' \\ '+B,...cb],r:ra.map((x,i)=>[x,...cb.map((_,j)=>mean.has(i+'|'+j)?mean.get(i+'|'+j).toFixed(3):'')])};
  const col=v=>`hsl(${hi>lo?Math.round(120*(v-lo)/(hi-lo)):60},60%,76%)`;
  $('sarI').textContent=`Mean ${($('sarV').selectedOptions[0]||{}).text} by ${A} (rows) × ${B} (columns); top 10 substituents each. Green is higher, red is lower; the small number is the compound count.`;
  $('sarO').innerHTML='<table style="border-collapse:collapse"><tr><th></th>'+cb.map(s=>`<th>${sarSv(s,80,56)}</th>`).join('')+'</tr>'+
   ra.map((s,i)=>`<tr><th>${sarSv(s,80,56)}</th>`+cb.map((_,j)=>{const k=i+'|'+j,v=mean.get(k);return v==null?'<td style="border:1px solid var(--ln)"></td>':`<td style="border:1px solid var(--ln);background:${col(v)};color:#111;text-align:center;min-width:64px"><b>${v.toFixed(2)}</b><div style="font-size:10px">n=${cell.get(k).length}</div></td>`}).join('')+'</tr>').join('')+'</table>';
}
$('bSar').onclick=sarOpen;$('sarX').onclick=()=>$('sardlg').close();$('sarGo').onclick=sarCalc;$('sarCl').onclick=sarCliffs;$('sarMx').onclick=sarMatrix;
$('sarO').addEventListener('click',e=>{const tr=e.target.closest('tr[data-p]');if(!tr)return;const o=$('sarO')._p[+tr.dataset.p];sel.add(o.a.i);sel.add(o.b.i);$('onlySel').checked=true;refresh();$('sardlg').close()});
;
/* ---------- SAR: matched molecular pairs and CSV export ---------- */
let sarLast=null;
function mmpCuts(smi){
  const m=OCL.Molecule.fromSmiles(smi);m.ensureHelperArrays(OCL.Molecule.cHelperRings);const out=[],n=m.getAllAtoms();
  const side=(s,x)=>{const S=new Set([s]),q=[s];for(let h=0;h<q.length;h++){const u=q[h];for(let k=0;k<m.getAllConnAtoms(u);k++){const v=m.getConnAtom(u,k);if(u===s&&v===x||S.has(v))continue;S.add(v);q.push(v)}}return S};
  const heavy=S=>[...S].filter(i=>m.getAtomicNo(i)>1).length;
  const frag=(keep,dm)=>{const c=m.getCompactCopy();c.setAtomicNo(dm,0);c.setAtomCustomLabel(dm,'*');for(let i=n-1;i>=0;i--)if(!keep.has(i))c.markAtomForDeletion(i);c.deleteMarkedAtomsAndBonds();return c.toSmiles()};
  for(let b=0;b<m.getAllBonds();b++){
    if(m.isRingBond(b)||m.getBondOrder(b)!==1)continue;
    const a=m.getBondAtom(0,b),c=m.getBondAtom(1,b);if(m.getAtomicNo(a)<2||m.getAtomicNo(c)<2)continue;
    const Sa=side(a,c),Sc=side(c,a),[sub,core,sr,cr]=heavy(Sc)<=heavy(Sa)?[Sc,Sa,c,a]:[Sa,Sc,a,c];
    if(heavy(sub)>12||heavy(core)<heavy(sub))continue;
    out.push({core:frag(new Set([...core,sr]),sr),sub:frag(new Set([...sub,cr]),cr)});
  }
  return out;
}
async function sarMmp(){
  const V=$('sarV').value,minN=+$('sarN').value||1,rs=view.filter(r=>r.v[V]!=null&&isFinite(r.v[V])).slice(0,5000),I=$('sarI');
  if(rs.length<2){I.textContent='Choose a value column that has data (step 1 adds pActivity).';return}
  const G=new Map();let t0=performance.now();
  for(let i=0;i<rs.length;i++){
    try{for(const f of mmpCuts(rs[i].smi))(G.get(f.core)||G.set(f.core,[]).get(f.core)).push({r:rs[i],s:f.sub})}catch(e){}
    if(performance.now()-t0>40){msg('Matched pairs: fragmenting '+i+' of '+rs.length);await tick();t0=performance.now()}
  }
  msg('');const T=new Map();
  for(const a of G.values()){if(a.length<2||a.length>150)continue;
    for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++){
      if(a[i].r===a[j].r||a[i].s===a[j].s)continue;
      const[x,y]=a[i].s<a[j].s?[a[i],a[j]]:[a[j],a[i]],k=x.s+'>>'+y.s,t=T.get(k)||T.set(k,{a:x.s,b:y.s,d:[],ids:new Set()}).get(k);
      t.d.push(y.r.v[V]-x.r.v[V]);t.ids.add(x.r.i);t.ids.add(y.r.i);
    }}
  const L=[...T.values()].filter(t=>t.d.length>=minN).sort((p,q)=>q.d.length-p.d.length),mean=a=>a.reduce((x,y)=>x+y,0)/a.length,txt=($('sarV').selectedOptions[0]||{}).text||V;
  I.textContent=L.length.toLocaleString()+' transformation'+(L.length===1?'':'s')+' with at least '+minN+' pair'+(minN===1?'':'s')+'. Δ = change in '+txt+' going from the left to the right group. Click a row to select its compounds. (Single-bond cuts only, groups up to 12 heavy atoms.)';
  $('sarO').innerHTML='<table style="border-collapse:collapse;width:100%"><thead><tr><th>Transformation</th><th>Pairs</th><th>Mean Δ</th><th>Range</th></tr></thead><tbody>'+
    L.slice(0,200).map((t,i)=>`<tr data-m="${i}" style="border-top:1px solid var(--ln);cursor:pointer;text-align:center"><td>${sarSv(t.a,90,64)} → ${sarSv(t.b,90,64)}</td><td>${t.d.length}</td><td><b>${mean(t.d).toFixed(2)}</b></td><td>${Math.min(...t.d).toFixed(2)} to ${Math.max(...t.d).toFixed(2)}</td></tr>`).join('')+'</tbody></table>';
  $('sarO')._m=L;$('sarO')._p=null;
  sarLast={f:'matched-pairs.csv',h:['From','To','Pairs','Mean delta','Min','Max'],r:L.map(t=>[t.a.replace(/\[\?\]/g,'*'),t.b.replace(/\[\?\]/g,'*'),t.d.length,mean(t.d).toFixed(3),Math.min(...t.d).toFixed(3),Math.max(...t.d).toFixed(3)])};
}
$('sarMm').onclick=sarMmp;
$('sarO').addEventListener('click',e=>{const tr=e.target.closest('tr[data-m]');if(!tr)return;for(const i of $('sarO')._m[+tr.dataset.m].ids)sel.add(i);$('onlySel').checked=true;refresh();$('sardlg').close()});
$('sarCsv').onclick=()=>{
  if(!sarLast){$('sarI').textContent='Run cliffs, matrix or matched pairs first.';return}
  const q=v=>'"'+String(v==null?'':v).replace(/"/g,'""')+'"',a=document.createElement('a');
  a.href=URL.createObjectURL(new Blob([[sarLast.h,...sarLast.r].map(r=>r.map(q).join(',')).join('\n')],{type:'text/csv'}));a.download=sarLast.f;a.click();
};
