/* MolTable: Multi-colour substructure and MCS highlighting in structures.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- structure highlighting: multi-colour substructure terms and MCS ---------- */
(function(){
  let qkey='',terms=null,bad=false;const cache=new Map();
  const subOn=()=>{const c=$('hlSub');return !!(c&&c.checked&&$('qmode').value==='sub'&&$('sub').value.trim())};
  const mcsOn=()=>{const c=$('hlMap');return !!(c&&c.checked&&$('qmode').value==='sim'&&$('smeth').value==='mcs'&&$('sub').value.trim()&&!simBusy)};
  function prep(){
    const q=$('sub').value.trim();if(q===qkey&&(terms||bad))return;
    qkey=q;cache.clear();terms=null;bad=false;qg=null;
    try{terms=subCompile(q)}catch(e){bad=true}
  }
  let qg=null,qgKey='';
  function queryGraph(){const q=$('sub').value.trim();if(qg&&qgKey===q)return qg;qg=graph(OCL.Molecule.fromSmiles(q));qgKey=q;return qg}
  function groupsFor(smi,budget){
    const m=OCL.Molecule.fromSmiles(smi);
    if(subOn()){prep();if(!terms)return null;const g=subHl(terms,m);return g.some(x=>x.atoms.size)?{m,g}:null}
    const rg=graph(m),pr=mcsPairs(queryGraph(),rg,20000,budget);if(!pr.length)return null;
    const atoms=new Set(pr.map(p=>p[1])),bonds=new Set();
    for(let b=0;b<m.getAllBonds();b++)if(atoms.has(m.getBondAtom(0,b))&&atoms.has(m.getBondAtom(1,b)))bonds.add(b);
    return {m,g:[{col:'#2aa6a0',atoms,bonds}]};
  }
  function draw(res,o){
    const m=res.m,n=m.getAllAtoms(),G=res.g;
    m.inventCoordinates();
    const X=[],Y=[];for(let i=0;i<n;i++){X.push(m.getAtomX(i));Y.push(m.getAtomY(i))}
    const x0=Math.min(...X),x1=Math.max(...X),y0=Math.min(...Y),y1=Math.max(...Y),W=o.W,H=o.H,p=o.p,fs=o.fs;
    const sc=Math.min(o.mx,(W-2*p)/Math.max(x1-x0,.5),(H-2*p)/Math.max(y1-y0,.5)),ox=(W-sc*(x1-x0))/2-sc*x0,oy=(H-sc*(y1-y0))/2-sc*y0;
    const px=i=>(ox+sc*X[i]).toFixed(1),py=i=>(oy+sc*Y[i]).toFixed(1),fid='hb'+(window.__hbn=(window.__hbn||0)+1);
    const bcol=new Map(),inAny=new Set();let bl='',l='',t='';
    for(const g of G){
      for(const i of g.atoms){inAny.add(i);if(m.getAtomicNo(i)!==1)bl+=`<circle cx="${px(i)}" cy="${py(i)}" r="${(sc*.72).toFixed(1)}" fill="${g.col}" fill-opacity=".5"/>`}
      for(const b of g.bonds)bcol.set(b,g.col);
    }
    for(let k=0;k<m.getAllBonds();k++){
      const a=m.getBondAtom(0,k),c=m.getBondAtom(1,k);if(m.getAtomicNo(a)===1||m.getAtomicNo(c)===1)continue;
      const bo=m.getBondOrder(k),dx=X[c]-X[a],dy=Y[c]-Y[a],L=Math.hypot(dx,dy)||1,off=W<150?2:3,nx=-dy/L*off,ny=dx/L*off,hb=bcol.has(k),w=hb?o.lw*1.9:o.lw,col=hb?bcol.get(k):'currentColor';
      const ln=(u,v)=>`<line x1="${(+px(a)+u).toFixed(1)}" y1="${(+py(a)+v).toFixed(1)}" x2="${(+px(c)+u).toFixed(1)}" y2="${(+py(c)+v).toFixed(1)}" stroke="${col}" stroke-width="${w.toFixed(1)}"/>`;
      l+=bo===2?ln(nx/2,ny/2)+ln(-nx/2,-ny/2):bo===3?ln(0,0)+ln(nx,ny)+ln(-nx,-ny):ln(0,0);
    }
    for(let i=0;i<n;i++){const z=m.getAtomicNo(i);if(z===6||z===1)continue;t+=`<circle cx="${px(i)}" cy="${py(i)}" r="${(fs*.62).toFixed(1)}" fill="${inAny.has(i)?'transparent':'var(--sf)'}"/><text x="${px(i)}" y="${(+py(i)+fs*.35).toFixed(1)}" text-anchor="middle" font-size="${fs}" fill="currentColor">${esc(m.getAtomLabel(i))}</text>`}
    return `<svg class="mhl" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" style="color:var(--ink);filter:none"><defs><filter id="${fid}" x="-30%" y="-30%" width="160%" height="160%"><feGaussianBlur stdDeviation="${(sc*.12).toFixed(1)}"/></filter></defs><g filter="url(#${fid})">${bl}</g><g stroke-linecap="round">${l}</g>${t}</svg>`;
  }
  const _t=thumb;
  thumb=function(r){
    const sb=subOn(),mc=!sb&&mcsOn();
    if(!sb&&!mc)return _t(r);
    const k=(sb?'s':'m')+'|'+$('sub').value.trim();
    if(cache.k!==k){cache.clear();cache.k=k}
    let v=cache.get(r.i);
    if(v===undefined){
      try{const res=groupsFor(r.smi,12);v=res?draw(res,{W:120,H:84,p:8,mx:24,lw:1.1,fs:9}):null}catch(e){v=null}
      if(cache.size>1500){const kk=cache.k;cache.clear();cache.k=kk}cache.set(r.i,v);
    }
    return v||_t(r);
  };
  const _sd=showDetail;
  showDetail=function(i){
    _sd(i);
    try{
      const sb=subOn(),mc=!sb&&mcsOn();if(!sb&&!mc)return;
      const h=document.querySelector('#detail .dsvg');if(!h)return;
      const res=groupsFor(rows[i].smi,60);if(res)h.innerHTML=draw(res,{W:260,H:190,p:26,mx:38,lw:1.6,fs:13});
    }catch(e){}
  };
  /* legend for multi-term queries */
  function legend(){
    const L=$('hlLeg');if(!L)return;L.innerHTML='';
    if($('qmode').value!=='sub'||!$('sub').value.trim()){return}
    prep();if(!terms){L.textContent=bad?'Query not understood.':'';return}
    let ci=0;const bits=[];
    for(const t of terms){
      const x=esc(t.text.length>26?t.text.slice(0,25)+'…':t.text);
      bits.push(t.neg?`<span>not ${x}</span>`:`<span><span style="color:${SUBCOL[ci++%SUBCOL.length]}">■</span> ${x}</span>`);
    }
    L.innerHTML=terms.length>1||terms[0].neg?bits.join(' &nbsp; '):'';
  }
  window.syncHl=()=>{$('hlSubL').hidden=$('qmode').value!=='sub';legend()};
  $('hlSub').addEventListener('change',()=>{rng='';body();if(cur>=0&&!$('detail').hidden)showDetail(cur)});
  $('hlMap').addEventListener('change',()=>{cache.clear();rng='';body()});
  $('sub').addEventListener('input',()=>{cache.clear();legend()});
  /* structural alert library: loads a built-in alert pattern as the query */
  const sel=$('alertPick');
  const og=(lbl,set)=>`<optgroup label="${lbl}">`+ALERTS.map((a,i)=>a[2]===set?`<option value="${i}">${esc(a[0].replace(/_/g,' '))}</option>`:'').join('')+'</optgroup>';
  sel.insertAdjacentHTML('beforeend',og('Assay interference (PAINS-type)','i')+og('Reactive and unwanted groups (Brenk-type)','r'));
  sel.addEventListener('change',()=>{
    if(sel.value==='')return;const a=ALERTS[+sel.value];sel.value='';
    $('sub').value='@'+a[1];
    const qm=$('qmode');
    if(qm.value!=='sub'){qm.value='sub';qm.dispatchEvent(new Event('change',{bubbles:true}))}
    updatePreview();legend();refresh();
  });
  syncHl();
})();
