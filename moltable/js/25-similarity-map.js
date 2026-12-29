/* MolTable: Similarity map (atom contributions).
   Part of the application, loaded in numbered order from index.html. */

/* ---------- similarity map (atom contributions) ---------- */
let smN=0;
function simMapSvg(smi,qs,meth,met,o){
  o=o||{};if(meth==='desc'||meth==='mcs')return null;
  const qf=fp(OCL.Molecule.fromSmiles(qs),meth),m=OCL.Molecule.fromSmiles(smi),n=m.getAllAtoms();
  const full=tani(qf,fp(m,meth),met),w=[];
  for(let i=0;i<n;i++){
    if(m.getAtomicNo(i)===1){w.push(0);continue}
    try{const c=OCL.Molecule.fromSmiles(smi);c.markAtomForDeletion(i);c.deleteMarkedAtomsAndBonds();w.push(full-tani(qf,fp(c,meth),met))}catch(e){w.push(0)}
  }
  const mx=Math.max(1e-9,...w.map(Math.abs));m.inventCoordinates();
  const X=[],Y=[];for(let i=0;i<n;i++){X.push(m.getAtomX(i));Y.push(m.getAtomY(i))}
  const x0=Math.min(...X),x1=Math.max(...X),y0=Math.min(...Y),y1=Math.max(...Y),W=o.W||260,H=o.H||190,p=o.p!=null?o.p:26,fs=o.fs||13,fid='sb'+(++smN);
  const s=Math.min(o.mx||38,(W-2*p)/Math.max(x1-x0,.5),(H-2*p)/Math.max(y1-y0,.5)),ox=(W-s*(x1-x0))/2-s*x0,oy=(H-s*(y1-y0))/2-s*y0;
  const px=i=>(ox+s*X[i]).toFixed(1),py=i=>(oy+s*Y[i]).toFixed(1);
  let b=`<g filter="url(#${fid})">`,l='',t='';
  for(let i=0;i<n;i++)if(w[i])b+=`<circle cx="${px(i)}" cy="${py(i)}" r="${(s*.75).toFixed(1)}" fill="${w[i]>0?'#2eaa55':'#e04848'}" fill-opacity="${Math.min(.9,Math.abs(w[i])/mx*.9).toFixed(2)}"/>`;
  b+='</g>';
  for(let k=0;k<m.getAllBonds();k++){
    const a=m.getBondAtom(0,k),c=m.getBondAtom(1,k);if(m.getAtomicNo(a)===1||m.getAtomicNo(c)===1)continue;
    const o=m.getBondOrder(k),dx=X[c]-X[a],dy=Y[c]-Y[a],L=Math.hypot(dx,dy)||1,bo=W<150?2:3,nx=-dy/L*bo,ny=dx/L*bo;
    const ln=(u,v)=>`<line x1="${(+px(a)+u).toFixed(1)}" y1="${(+py(a)+v).toFixed(1)}" x2="${(+px(c)+u).toFixed(1)}" y2="${(+py(c)+v).toFixed(1)}"/>`;
    l+=o===2?ln(nx/2,ny/2)+ln(-nx/2,-ny/2):o===3?ln(0,0)+ln(nx,ny)+ln(-nx,-ny):ln(0,0);
  }
  for(let i=0;i<n;i++){const z=m.getAtomicNo(i);if(z===6||z===1)continue;t+=`<circle cx="${px(i)}" cy="${py(i)}" r="${(fs*.62).toFixed(1)}" fill="var(--sf)"/><text x="${px(i)}" y="${(+py(i)+fs*.35).toFixed(1)}" text-anchor="middle" font-size="${fs}" fill="currentColor">${esc(m.getAtomLabel(i))}</text>`}
  return `<svg viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" style="color:var(--ink);filter:none"><defs><filter id="${fid}" x="-30%" y="-30%" width="160%" height="160%"><feGaussianBlur stdDeviation="${(s*.18).toFixed(1)}"/></filter></defs>${b}<g stroke="currentColor" stroke-width="${o.lw||1.6}" stroke-linecap="round">${l}</g>${t}</svg>`;
}
(function(){
  const mapc=new Map();let mkey='';
  const hlOn=()=>{const c=$('hlMap');return c&&c.checked&&$('qmode').value==='sim'&&$('sub').value.trim()&&!simBusy&&$('smeth').value!=='desc'&&$('smeth').value!=='mcs'};
  const _th=thumb;
  thumb=function(r){
    if(!hlOn()||r.v.sim==null)return _th(r);
    const k=$('sub').value.trim()+'|'+$('smeth').value+'|'+$('smet').value+'|'+tvA+','+tvB;
    if(k!==mkey){mapc.clear();mkey=k}
    let v=mapc.get(r.i);
    if(v===undefined){try{v=simMapSvg(r.smi,$('sub').value.trim(),$('smeth').value,$('smet').value,{W:120,H:84,p:8,mx:24,lw:1.1,fs:9})}catch(e){v=null}
      if(mapc.size>1500)mapc.clear();mapc.set(r.i,v)}
    return v||_th(r);
  };
  const hc=$('hlMap');if(hc)hc.addEventListener('change',()=>{rng='';body();if(cur>=0&&!$('detail').hidden)showDetail(cur)});
  const _sd=showDetail;
  showDetail=function(i){
    _sd(i);
    try{
      const qs=$('sub').value.trim();if($('qmode').value!=='sim'||!qs)return;
      const svg=simMapSvg(rows[i].smi,qs,$('smeth').value,$('smet').value),h=document.querySelector('#detail .dsvg');if(!h)return;
      const old=document.getElementById('simMap');if(old)old.remove();
      h.insertAdjacentHTML('afterend',`<div id="simMap" style="margin:8px 0"><div style="font-size:12px;margin-bottom:2px"><b>Similarity map</b> vs query</div>${svg||'<div style="font-size:12px;opacity:.7">Not available for this similarity method. Choose a fingerprint method.</div>'}<div style="font-size:11px;opacity:.75"><span style="color:#2eaa55">■</span> atoms that raise similarity &nbsp; <span style="color:#e04848">■</span> atoms that lower it</div></div>`);
    }catch(e){}
  };
})();
