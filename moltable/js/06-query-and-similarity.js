/* MolTable: Substructure query, structure editor and similarity search (fingerprints, metrics, MCS).
   Part of the application, loaded in numbered order from index.html. */

/* ---------- substructure query: drop a structure or draw one ---------- */
function updatePreview(){
  const v=$('sub').value.trim(),p=$('qprev');
  if(!v){p.textContent='Drop a structure from the table here, or draw one';return}
  const tk=v.split(/\s+/);
  if(window.OCL&&tk.length===1&&!/^[!@]/.test(v)&&!v.includes('|')){try{p.innerHTML=OCL.Molecule.fromSmiles(v).toSVG(170,110);return}catch(e){}}
  let ok=true;try{if($('qmode').value==='sub')subCompile(v)}catch(e){ok=false}
  if(window.OCL&&tk.length>1||/[!@|]/.test(v)){p.textContent=ok?(tk.length>1?tk.length+' terms: ':'Pattern: ')+v:'Not a valid query'}
  else p.textContent='Not a valid SMILES';
}
function setQuery(smi){$('sub').value=smi;updatePreview();refresh()}
const qb=$('qbox');
qb.addEventListener('dragover',e=>{e.preventDefault();qb.classList.add('over')});
qb.addEventListener('dragleave',()=>qb.classList.remove('over'));
qb.addEventListener('drop',e=>{e.preventDefault();qb.classList.remove('over');const s=(e.dataTransfer.getData('text/plain')||'').trim();if(s)setQuery(s)});
const tw=$('t').parentNode;
tw.addEventListener('dragstart',e=>{
  const tr=e.target.closest&&e.target.closest('[data-i]');if(!tr)return;
  e.dataTransfer.setData('text/plain',rows[+tr.dataset.i].smi);e.dataTransfer.effectAllowed='copy';
});
tw.addEventListener('dblclick',e=>{const el=e.target.closest('td.th,.tile');if(el)setQuery(rows[+el.closest('[data-i]').dataset.i].smi)});
$('bQclr').onclick=()=>setQuery('');
let ed=null,edRow=null;
$('bDraw').onclick=()=>{edRow=null;openEd()};
function openEd(){
  if(!window.OCL){msg('The chemistry library did not load, so the editor is unavailable.');return}
  $('edT').textContent=edRow?'Edit structure':'Draw a substructure query';$('eOk').textContent=edRow?'Apply changes':'Search';
  $('edlg').showModal();
  try{
    if(!ed){const SE=OCL.StructureEditor;ed=SE.createSVGEditor?SE.createSVGEditor('edit',1.5):SE.create('edit')}
    const v=edRow?edRow.smi:$('sub').value.trim();
    if(v){try{ed.setSmiles(v)}catch(_){ed.setMolecule(OCL.Molecule.fromSmiles(v))}}
    else{try{ed.setSmiles('')}catch(_){try{ed.clearAll()}catch(__){}}}
  }catch(e){$('edlg').close();msg('Could not start the structure editor: '+(e&&e.message||e))}
}
$('eX').onclick=()=>$('edlg').close();
$('edlg').addEventListener('close',()=>{edRow=null});
$('eOk').onclick=()=>{
  const row=edRow;let m=null;try{m=ed&&ed.getMolecule()}catch(e){}
  $('edlg').close();
  if(row){applyStructure(row,m);return}
  if(m&&m.getAllAtoms()>0)setQuery(m.toSmiles());else if(m)setQuery('');
};

/* ---------- similarity search ---------- */
let simKey='';
function hs(a,b){let h=Math.imul(a^0x9e3779b9,0x85ebca6b)^Math.imul(b+0x7f4a7c15,0xc2b2ae35);h^=h>>>15;h=Math.imul(h,0x2c1b3c6d);h^=h>>>12;return h>>>0}
function graph(m){
  try{m.ensureHelperArrays(OCL.Molecule.cHelperRings)}catch(e){}
  const n=m.getAllAtoms(),el=[],adj=[],z=[],ar=[],ch=[],h=[];
  for(let i=0;i<n;i++){
    let a=0;try{a=m.isAromaticAtom(i)?1:0}catch(e){}
    const zz=m.getAtomicNo(i),c=m.getAtomCharge(i)||0;
    el.push(zz*16+(c+4)*2+a);z.push(zz);ar.push(a);ch.push(c);adj.push([]);
    let hh=-1;try{const q=m.getAllHydrogens(i);if(typeof q==='number'&&q>=0)hh=q}catch(e){}
    h.push(hh);
  }
  for(let b=0,nb=m.getAllBonds();b<nb;b++){
    const i=m.getBondAtom(0,b),j=m.getBondAtom(1,b);let t=m.getBondOrder(b);
    try{if(m.isAromaticBond(b))t=4}catch(e){}
    adj[i].push([j,t]);adj[j].push([i,t]);
  }
  const VAL={5:3,6:4,7:3,8:2,9:1,15:3,16:2,17:1,35:1,53:1};
  for(let i=0;i<n;i++)if(h[i]<0){
    let sm=0;for(const[,t]of adj[i])sm+=t===4?1.5:t;
    let v=VAL[z[i]];if(v==null){h[i]=0;continue}
    if(ch[i]!==0){if(z[i]===7||z[i]===8||z[i]===15||z[i]===16)v+=ch[i];else v-=Math.abs(ch[i])}
    h[i]=Math.max(0,Math.round(v-sm));
  }
  return{n,el,adj,z,ar,ch,h};
}
function morgan(g,R){R=R||2;
  const bits=new Set();let cur=g.el.map((e,i)=>hs(e,g.adj[i].length));cur.forEach(h=>bits.add(h%2048));
  for(let r=1;r<=R;r++){
    cur=cur.map((h,i)=>{let v=h;for(const x of g.adj[i].map(([j,t])=>hs(cur[j],t)).sort((p,q)=>p-q))v=hs(v,x);return v});
    cur.forEach(h=>bits.add(h%2048));
  }
  return bits;
}
function pairs(g){
  const bits=new Set(),ty=g.el.map((e,i)=>hs(e,g.adj[i].length));
  for(let a=0;a<g.n;a++){
    const d=new Array(g.n).fill(-1),q=[a];d[a]=0;
    for(let h=0;h<q.length;h++){const x=q[h];for(const[y]of g.adj[x])if(d[y]<0){d[y]=d[x]+1;q.push(y)}}
    for(let b=a+1;b<g.n;b++)if(d[b]>0)bits.add(hs(hs(Math.min(ty[a],ty[b]),Math.max(ty[a],ty[b])),Math.min(d[b],30))%2048);
  }
  return bits;
}
function paths(g){
  const bits=new Set();let cnt=0;
  const fold=a=>{let h=7;for(const x of a)h=hs(h,x);return h};
  const rec=(seq,vis,at,len)=>{
    if(seq.length===1)bits.add(hs(seq[0],1)%2048);else bits.add(Math.min(fold(seq),fold(seq.slice().reverse()))%2048);
    if(len>=6||cnt++>40000)return;
    for(const[j,t]of g.adj[at]){if(vis.has(j))continue;vis.add(j);seq.push(t,g.el[j]);rec(seq,vis,j,len+1);seq.length-=2;vis.delete(j)}
  };
  for(let a=0;a<g.n;a++)rec([g.el[a]],new Set([a]),a,0);
  return bits;
}
function torsions(g){
  const bits=new Set(),ty=g.el.map((e,i)=>hs(e,g.adj[i].length));
  const fold=a=>{let h=11;for(const x of a)h=hs(h,x);return h};
  for(let a=0;a<g.n;a++)for(const[b,t1]of g.adj[a])for(const[c,t2]of g.adj[b]){if(c===a)continue;
    for(const[d,t3]of g.adj[c]){if(d===a||d===b)continue;
      const f=[ty[a],t1,ty[b],t2,ty[c],t3,ty[d]],r=[ty[d],t3,ty[c],t2,ty[b],t1,ty[a]];
      bits.add(Math.min(fold(f),fold(r))%2048)}}
  if(!bits.size)for(let a=0;a<g.n;a++)bits.add(hs(ty[a],3)%2048);
  return bits;
}
function ringInfo(g){
  const n=g.n,seen=new Array(n).fill(false);let comp=0,nb=0;
  for(let s0=0;s0<n;s0++)if(!seen[s0]){comp++;const q=[s0];seen[s0]=true;for(let k=0;k<q.length;k++)for(const[y]of g.adj[q[k]])if(!seen[y]){seen[y]=true;q.push(y)}}
  const ra=new Int32Array(n),rbc=new Int32Array(n),sizes=new Set();
  for(let a=0;a<n;a++)for(const[b]of g.adj[a]){
    if(b<=a)continue;nb++;
    const d=new Int32Array(n).fill(-1);d[a]=0;const q=[a];let f=-1;
    for(let k=0;k<q.length&&f<0;k++){const x=q[k];for(const[y]of g.adj[x]){if(x===a&&y===b)continue;if(d[y]<0){d[y]=d[x]+1;if(y===b){f=d[y];break}q.push(y)}}}
    if(f>0){const sz=f+1;sizes.add(sz);rbc[a]++;rbc[b]++;if(!ra[a]||sz<ra[a])ra[a]=sz;if(!ra[b]||sz<ra[b])ra[b]=sz}
  }
  return{nb,cyc:nb-n+comp,ra,rbc,sizes};
}
function atomFeat(g,i){
  const z=g.z[i],h=g.h[i],ch=g.ch[i],ar=g.ar[i],nb=g.adj[i];let f=0;
  const amideN=nb.some(([j])=>g.z[j]===6&&g.adj[j].some(([k,t])=>t===2&&(g.z[k]===8||g.z[k]===16||g.z[k]===7)));
  const arNb=nb.some(([j])=>g.ar[j]);
  if((z===7||z===8)&&h>0)f|=1;
  if(z===8)f|=2;
  else if(z===7&&ch<=0){if(ar){if(nb.length===2&&h===0)f|=2}else if(!amideN&&!arNb)f|=2}
  if(z===7&&!ar&&ch===0&&!amideN&&!arNb&&nb.length+h===3&&nb.every(([j,t])=>t===1&&g.z[j]===6&&!g.ar[j]))f|=4;
  if(z===7&&ch>0&&!nb.some(([j])=>g.z[j]===8&&g.ch[j]<0))f|=4;
  if(z===8&&(h>0||ch<0)&&nb.some(([j,t])=>t===1&&(g.z[j]===6||g.z[j]===15||g.z[j]===16)&&g.adj[j].some(([k,t2])=>k!==i&&g.z[k]===8&&(t2===2||g.ch[k]<0))))f|=8;
  if(z===6&&!ar&&!nb.some(([j])=>g.z[j]!==6&&g.z[j]!==1))f|=16;
  else if(z===17||z===35||z===53)f|=16;
  else if(z===16&&h===0&&nb.length===2&&!nb.some(([,t])=>t===2))f|=16;
  if(ar)f|=32;
  return f;
}
function featDist(g){
  const D=[];
  for(let a=0;a<g.n;a++){const d=new Int32Array(g.n).fill(-1),q=[a];d[a]=0;for(let k=0;k<q.length;k++){const x=q[k];for(const[y]of g.adj[x])if(d[y]<0){d[y]=d[x]+1;q.push(y)}}D.push(d)}
  return D;
}
function pharmPairs(g){
  const bits=new Set(),T=[1,2,4,8,16,32],F=[];
  for(let i=0;i<g.n;i++){const f=atomFeat(g,i),l=[];for(let t=0;t<6;t++)if(f&T[t])l.push(t);F.push(l)}
  const D=featDist(g);
  for(let a=0;a<g.n;a++)if(F[a].length)for(let b=a+1;b<g.n;b++){
    const d=D[a][b];if(d<1||!F[b].length)continue;
    const bin=d<=2?0:d<=7?d-2:d<=9?6:7;
    for(const x of F[a])for(const y of F[b]){const i1=Math.min(x,y),i2=Math.max(x,y);bits.add((i1*6-i1*(i1-1)/2+(i2-i1))*8+bin)}
  }
  return bits;
}
function tpPairs(g){
  const bits=new Set(),F=[];
  for(let i=0;i<g.n;i++){const f=atomFeat(g,i),l=[];if(f&1)l.push(0);if(f&2)l.push(1);if(f&4)l.push(2);if(f&8)l.push(3);if(f&48)l.push(4);F.push(l)}
  const D=featDist(g);
  for(let a=0;a<g.n;a++)if(F[a].length)for(let b=a+1;b<g.n;b++){
    const d=D[a][b];if(d<1||!F[b].length)continue;
    for(const x of F[a])for(const y of F[b]){const i1=Math.min(x,y),i2=Math.max(x,y);bits.add((i1*5-i1*(i1-1)/2+(i2-i1))*16+Math.min(d,15))}
  }
  return bits;
}
function fcfp(g,R){
  const inv=[];
  for(let i=0;i<g.n;i++){const z=g.z[i];inv.push(atomFeat(g,i)|((z===9||z===17||z===35||z===53)?64:0))}
  return morgan({n:g.n,adj:g.adj,el:inv},R);
}
function maccs(g){
  const b=new Set(),ri=ringInfo(g),n=g.n,cnt={};
  for(let i=0;i<n;i++)cnt[g.z[i]]=(cnt[g.z[i]]||0)+1;
  const ELS=[3,5,9,11,12,14,15,16,17,19,20,26,29,30,33,34,35,50,53];
  ELS.forEach((e,i)=>{if(cnt[e])b.add(i)});
  let oth=0;for(const z in cnt)if(ELS.indexOf(+z)<0&&[1,6,7,8].indexOf(+z)<0)oth++;
  if(oth)b.add(19);
  const th=(base,c,ts)=>ts.forEach((t,i)=>{if(c>=t)b.add(base+i)});
  const hal=(cnt[9]||0)+(cnt[17]||0)+(cnt[35]||0)+(cnt[53]||0);
  th(20,cnt[6]||0,[1,3,6,9,12,16,20,25]);th(28,cnt[7]||0,[1,2,3,4,5]);th(33,cnt[8]||0,[1,2,3,4,5]);
  th(38,cnt[16]||0,[1,2,3]);th(41,hal,[1,2,3,4,6]);th(46,cnt[9]||0,[1,2,3]);
  th(49,n,[5,10,15,20,25,30,40,50]);th(57,ri.cyc,[1,2,3,4,5,6]);
  [3,4,5,6,7,8].forEach((s0,i)=>{if(ri.sizes.has(s0))b.add(63+i)});
  if([...ri.sizes].some(s0=>s0>8))b.add(69);
  let na=0,fused=0,hetRing=0,aroHet=0;
  for(let i=0;i<n;i++){if(g.ar[i]){na++;if(g.z[i]!==6)aroHet++}if(ri.rbc[i]>=3)fused++;if(ri.rbc[i]>0&&g.z[i]!==6)hetRing++}
  th(70,na,[5,6,10,12,14]);th(75,fused,[1,2,4]);th(78,hetRing,[1,2,3]);th(81,aroHet,[1,2,3]);
  const cls=z=>z===6?0:z===7?1:z===8?2:z===16?3:z===15?4:(z===9||z===17||z===35||z===53)?5:6;
  for(let a=0;a<n;a++)for(const[c,t]of g.adj[a]){
    if(c<=a)continue;const x=Math.min(cls(g.z[a]),cls(g.z[c])),y=Math.max(cls(g.z[a]),cls(g.z[c]));
    b.add(100+(x*7-x*(x-1)/2+(y-x))*4+Math.min(t,4)-1);
  }
  const N=(i,zz,tt)=>g.adj[i].filter(([j,t])=>g.z[j]===zz&&(tt==null||t===tt)).length;
  for(let i=0;i<n;i++){
    const z=g.z[i],h=g.h[i],ch=g.ch[i],deg=g.adj[i].length,ar=g.ar[i];
    if(z===6){
      const dO=N(i,8,2),nN=N(i,7),nO1=N(i,8,1),nC=N(i,6);
      if(dO){b.add(220);
        if(nO1&&g.adj[i].some(([j,t])=>t===1&&g.z[j]===8&&(g.h[j]>0||g.ch[j]<0)))b.add(221);
        if(nO1&&g.adj[i].some(([j,t])=>t===1&&g.z[j]===8&&g.h[j]===0&&g.ch[j]===0))b.add(222);
        if(nN)b.add(223);if(nN&&(nN>1||nO1))b.add(224);
        if(h>0)b.add(226);else if(nC===2&&!nN&&!nO1)b.add(225);
      }
      if(N(i,7,3))b.add(227);
      if(N(i,9)>=3)b.add(246);
      if(g.adj[i].some(([j,t])=>t===2&&g.z[j]===6&&!ar))b.add(247);
      if(g.adj[i].some(([j,t])=>t===3&&g.z[j]===6))b.add(248);
      if(g.adj[i].some(([j,t])=>t===2&&g.z[j]===7&&!ar))b.add(242);
      if(!ar&&deg===4)b.add(253);else if(!ar&&deg===3&&!g.adj[i].some(([,t])=>t>1))b.add(254);
    }else if(z===7){
      if(ch>0&&N(i,8)>=2)b.add(228);
      if(ch>0&&g.adj[i].some(([j])=>g.z[j]===8&&g.ch[j]<0)&&N(i,8)===1)b.add(251);
      if(ch>0&&!ar)b.add(240);
      if(ar){b.add(249);if(h>0)b.add(250)}
      else{
        const amide=g.adj[i].some(([j])=>g.z[j]===6&&g.adj[j].some(([k,t])=>t===2&&g.z[k]===8));
        if(!amide&&ch===0){if(h===2)b.add(237);else if(h===1)b.add(238);else if(deg===3&&h===0)b.add(239)}
        if(g.adj[i].some(([j])=>g.ar[j])&&!amide)b.add(241);
        if(N(i,7,2))b.add(243);
        if(N(i,7,1))b.add(244);
      }
    }else if(z===8){
      if(h>0&&deg===1){const j=g.adj[i][0][0];if(g.ar[j])b.add(233);else if(g.z[j]===6&&!g.adj[j].some(([k,t])=>t===2&&g.z[k]===8))b.add(232)}
      if(h===0&&ch===0&&deg===2&&g.adj[i].every(([j,t])=>t===1&&g.z[j]===6&&!g.adj[j].some(([k,t2])=>t2===2&&g.z[k]===8)))b.add(234);
    }else if(z===16){
      const dO=N(i,8,2);
      if(dO>=2){b.add(230);if(N(i,7))b.add(229)}else if(dO===1)b.add(231);
      if(h===0&&deg===2&&dO===0&&g.adj[i].every(([j])=>g.z[j]===6))b.add(235);
      if(h>0)b.add(236);
    }else if(z===15&&N(i,8,2))b.add(252);
    if((z===9||z===17||z===35||z===53)&&g.adj[i].some(([j])=>g.ar[j]))b.add(245);
  }
  return b;
}
function fpSet(m,meth){
  if(meth==='ocl'){const idx=m.getIndex(),s=new Set();for(let k=0;k<idx.length;k++)for(let b=0;b<32;b++)if((idx[k]>>>b)&1)s.add(k*32+b);return s}
  const g=graph(m);return meth==='morgan'?morgan(g,2):meth==='morgan1'?morgan(g,1):meth==='morgan3'?morgan(g,3):meth==='ap'?pairs(g):meth==='tt'?torsions(g):meth==='fcfp'?fcfp(g,2):meth==='fcfp3'?fcfp(g,3):meth==='maccs'?maccs(g):meth==='pharm'?pharmPairs(g):meth==='tpp'?tpPairs(g):paths(g);
}
function fp(m,meth){return Int32Array.from(fpSet(m,meth)).sort()}
function fpOf(r,meth){return r.fp[meth]||(r.fp[meth]=fp(OCL.Molecule.fromSmiles(r.smi),meth))}
let tvA=.8,tvB=.2;
function tani(x,y,met){
  let i=0,j=0,c=0;
  while(i<x.length&&j<y.length){if(x[i]===y[j]){c++;i++;j++}else if(x[i]<y[j])i++;else j++}
  met=met||'tani';if(!x.length||!y.length)return 0;
  if(met==='dice')return 2*c/(x.length+y.length);
  if(met==='cos')return c/Math.sqrt(x.length*y.length);
  if(met==='ovl')return c/x.length;
  if(met==='tver'){const d=tvA*(x.length-c)+tvB*(y.length-c)+c;return d?c/d:0}
  const u=x.length+y.length-c;return u?c/u:0;
}
function calcP(m){const p=new OCL.MoleculeProperties(m);return{mw:m.getMolecularFormula().relativeWeight,logp:p.logP,logs:p.logS,tpsa:p.polarSurfaceArea,hbd:p.donorCount,hba:p.acceptorCount,rot:p.rotatableBondCount}}
const gc=new Map();
function mcsSize(A,B,cap,ms){
  const na=A.n,nb=B.n;if(!na||!nb)return 0;
  const ba=new Int8Array(na*na),bb=new Int8Array(nb*nb);
  for(let i=0;i<na;i++)for(const[j,t]of A.adj[i])ba[i*na+j]=t;
  for(let i=0;i<nb;i++)for(const[j,t]of B.adj[i])bb[i*nb+j]=t;
  const V=[];
  for(let i=0;i<na;i++)for(let j=0;j<nb;j++)if(A.z[i]===B.z[j]&&A.ar[i]===B.ar[j])V.push(i*nb+j);
  if(!V.length)return 0;
  V.sort((p,q)=>{const dp=Math.abs(A.adj[(p/nb)|0].length-B.adj[p%nb].length),dq=Math.abs(A.adj[(q/nb)|0].length-B.adj[q%nb].length);return dp-dq||A.adj[(q/nb)|0].length-A.adj[(p/nb)|0].length});
  let best=0,nodes=0,stop=false;const t0=performance.now(),R=[];
  const rec=P=>{
    if(R.length>best)best=R.length;
    if(stop||R.length+P.length<=best)return;
    {const si=new Set(),sj=new Set();for(const w of P){si.add((w/nb)|0);sj.add(w%nb)}if(R.length+Math.min(si.size,sj.size)<=best)return}
    if((++nodes&127)===0&&(nodes>cap||performance.now()-t0>ms)){stop=true;return}
    const dn=new Uint8Array(P.length);let left=P.length;
    for(let k=0;k<P.length;k++){
      if(R.length+left<=best)return;
      const v=P[k],iv=(v/nb)|0,jv=v%nb;
      if(R.length){let c=false;for(const u of R)if(ba[((u/nb)|0)*na+iv]){c=true;break}if(!c)continue}
      const np=[];
      for(let m=0;m<P.length;m++){if(m===k||dn[m])continue;const w=P[m],iw=(w/nb)|0,jw=w%nb;if(iw!==iv&&jw!==jv&&ba[iv*na+iw]===bb[jv*nb+jw])np.push(w)}
      R.push(v);rec(np);R.pop();
      if(stop)return;
      dn[k]=1;left--;
    }
  };
  rec(V);
  return best;
}
function mcsPairs(A,B,cap,ms){
  const na=A.n,nb=B.n;if(!na||!nb)return [];
  const ba=new Int8Array(na*na),bb=new Int8Array(nb*nb);
  for(let i=0;i<na;i++)for(const[j,t]of A.adj[i])ba[i*na+j]=t;
  for(let i=0;i<nb;i++)for(const[j,t]of B.adj[i])bb[i*nb+j]=t;
  const V=[];
  for(let i=0;i<na;i++)for(let j=0;j<nb;j++)if(A.z[i]===B.z[j]&&A.ar[i]===B.ar[j])V.push(i*nb+j);
  if(!V.length)return [];
  V.sort((p,q)=>{const dp=Math.abs(A.adj[(p/nb)|0].length-B.adj[p%nb].length),dq=Math.abs(A.adj[(q/nb)|0].length-B.adj[q%nb].length);return dp-dq||A.adj[(q/nb)|0].length-A.adj[(p/nb)|0].length});
  let best=0,bestR=[],nodes=0,stop=false;const t0=performance.now(),R=[];
  const rec=P=>{
    if(R.length>best){best=R.length;bestR=R.slice()}
    if(stop||R.length+P.length<=best)return;
    {const si=new Set(),sj=new Set();for(const w of P){si.add((w/nb)|0);sj.add(w%nb)}if(R.length+Math.min(si.size,sj.size)<=best)return}
    if((++nodes&127)===0&&(nodes>cap||performance.now()-t0>ms)){stop=true;return}
    const dn=new Uint8Array(P.length);let left=P.length;
    for(let k=0;k<P.length;k++){
      if(R.length+left<=best)return;
      const v=P[k],iv=(v/nb)|0,jv=v%nb;
      if(R.length){let c=false;for(const u of R)if(ba[((u/nb)|0)*na+iv]){c=true;break}if(!c)continue}
      const np=[];
      for(let m=0;m<P.length;m++){if(m===k||dn[m])continue;const w=P[m],iw=(w/nb)|0,jw=w%nb;if(iw!==iv&&jw!==jv&&ba[iv*na+iw]===bb[jv*nb+jw])np.push(w)}
      R.push(v);rec(np);R.pop();
      if(stop)return;
      dn[k]=1;left--;
    }
  };
  rec(V);
  return bestR.map(v=>[(v/nb)|0,v%nb]);
}
let simBusy=false,simTok=0,subTok=0;
const tick=()=>new Promise(x=>setTimeout(x));
async function simRun(ss){
  const meth=$('smeth').value,met=$('smet').value,pa=parseFloat($('tvA').value),pb=parseFloat($('tvB').value);
  tvA=isFinite(pa)&&pa>=0?pa:.8;tvB=isFinite(pb)&&pb>=0?pb:.2;
  const key=ss+'|'+meth+'|'+met+(met==='tver'?'|'+tvA+','+tvB:'');
  if(key===simKey)return;
  simKey=key;const tok=++simTok,rs=rows;
  const clr=()=>{for(const r of rs)r.v.sim=null};
  if(!ss){clr();simBusy=false;return}
  let qm;try{qm=OCL.Molecule.fromSmiles(ss)}catch(e){clr();simBusy=false;msg('The query SMILES is not valid.');return}
  simBusy=true;
  try{
    if(meth==='desc'){
      const ks=BASE.map(b=>b[0]),q=calcP(qm),mu={},sdv={};
      for(const k of ks){
        let s=0,n=0;for(const r of rs)if(r.v[k]!=null){s+=r.v[k];n++}
        mu[k]=s/(n||1);let v=0;for(const r of rs)if(r.v[k]!=null)v+=(r.v[k]-mu[k])**2;sdv[k]=Math.sqrt(v/(n||1))||1;
      }
      for(const r of rs){let d=0;for(const k of ks)d+=((r.v[k]-q[k])/sdv[k])**2;r.v.sim=1/(1+Math.sqrt(d/ks.length))}
    }else if(meth==='mcs'){
      const qg=graph(qm);let t0=performance.now();const st=t0;
      for(let i=0;i<rs.length;i++){
        if(tok!==simTok||rows!==rs)return;
        const r=rs[i];let g2=gc.get(r.i);
        if(!g2){g2=graph(OCL.Molecule.fromSmiles(r.smi));if(gc.size>4000)gc.clear();gc.set(r.i,g2)}
        const sz=mcsSize(qg,g2,20000,25);r.v.sim=sz/((qg.n+g2.n-sz)||1);
        if(performance.now()-t0>40){msg('Maximum common substructure similarity… '+i.toLocaleString()+' of '+rs.length.toLocaleString()+etaTxt(st,i,rs.length));await tick();t0=performance.now()}
      }
    }else{
      const qf=fp(qm,meth);let t0=performance.now();
      for(let i=0;i<rs.length;i++){
        if(tok!==simTok||rows!==rs)return;
        const r=rs[i],c=fpOf(r,meth);
        r.v.sim=tani(qf,c,met);
        if(performance.now()-t0>40){msg('Similarity search… '+i+' of '+rs.length);await tick();t0=performance.now()}
      }
    }
    if(tok!==simTok)return;
    simBusy=false;msg('');sk='sim';sd=-1;refresh();
  }catch(e){simBusy=false;simKey='';clr();msg('Similarity search failed: '+(e&&e.message||e))}
}
const SUBCOL=['#FD7B41','#2aa6a0','#9b6bdb','#e0568f','#c9a100'];
function qMatches(g,q,cap){
  const out=[],n=q.n,map=new Int32Array(n).fill(-1),used=new Uint8Array(g.n);
  const bt=(a,b)=>{const A=g.adj[a];for(let k=0;k<A.length;k++)if(A[k][0]===b)return A[k][1];return 0};
  const rec=k=>{
    if(k===n){out.push(Array.from(map));return out.length>=cap}
    const tryA=c=>{
      if(used[c]||!q.at[k](g,c))return false;
      const E=q.ed[k];
      for(let e=0;e<E.length;e++){const t=bt(c,map[E[e][0]]);if(!t||!E[e][1](t))return false}
      map[k]=c;used[c]=1;
      if(rec(k+1))return true;
      used[c]=0;map[k]=-1;return false;
    };
    const P=q.par[k];
    if(P<0){for(let c=0;c<g.n;c++)if(tryA(c))return true;return false}
    const A=g.adj[map[P]];
    for(let m=0;m<A.length;m++)if(q.pb[k](A[m][1])&&tryA(A[m][0]))return true;
    return false;
  };
  rec(0);return out;
}
/* Query syntax: terms separated by spaces are ANDed; "|" inside a term means OR; a leading "!" means NOT;
   a leading "@" forces the built-in SMARTS-style engine (otherwise SMILES is tried first, then SMARTS). */
function subAlt(a,force){
  if(!force){
    try{const f=OCL.Molecule.fromSmiles(a);f.setFragment(true);const S=new OCL.SSSearcher();S.setFragment(f);return{S}}catch(e){}
  }
  try{return{q:qParse(a)}}catch(e){throw new Error('"'+a+'" is not a valid SMILES or SMARTS pattern ('+(e&&e.message||e)+')')}
}
function subCompile(ss){
  const terms=[];
  for(const tk0 of ss.trim().split(/\s+/).filter(Boolean)){
    let tk=tk0,neg=false,force=false;
    if(tk[0]==='!'){neg=true;tk=tk.slice(1)}
    if(tk[0]==='@'){force=true;tk=tk.slice(1)}
    const alts=tk.split('|').filter(Boolean).map(a=>subAlt(a,force));
    if(!alts.length)throw new Error('empty term');
    terms.push({neg,alts,text:tk0});
  }
  if(!terms.length)throw new Error('empty query');
  return terms;
}
function subTest(terms,m){
  let g=null;
  for(const t of terms){
    let hit=false;
    for(const a of t.alts){
      if(a.S){a.S.setMolecule(m);if(a.S.isFragmentInMolecule()){hit=true;break}}
      else{g=g||graph(m);if(qMatch(g,a.q)){hit=true;break}}
    }
    if(hit===t.neg)return false;
  }
  return true;
}
function subHl(terms,m){
  const out=[];let g=null,ci=0;const nb=m.getAllBonds();
  for(const t of terms){
    if(t.neg)continue;
    const col=SUBCOL[ci++%SUBCOL.length],atoms=new Set(),bonds=new Set();
    for(const a of t.alts){
      let maps=[];
      if(a.S){
        a.S.setMolecule(m);
        if(a.S.isFragmentInMolecule()){
          const CM=OCL.SSSearcher&&OCL.SSSearcher.cCountModeOverlapping;
          try{CM!=null?a.S.findFragmentInMolecule(CM):a.S.findFragmentInMolecule()}catch(e){}
          try{maps=(a.S.getMatchList()||[]).map(x=>Array.from(x))}catch(e){}
        }
      }else{g=g||graph(m);maps=qMatches(g,a.q,64)}
      for(const mp of maps){
        const st=new Set(mp);for(const x of mp)atoms.add(x);
        for(let b=0;b<nb;b++)if(st.has(m.getBondAtom(0,b))&&st.has(m.getBondAtom(1,b)))bonds.add(b);
      }
    }
    out.push({col,atoms,bonds,text:t.text});
  }
  return out;
}
async function subRun(ss){
  const tok=++subTok,rs=rows;let T;
  try{T=subCompile(ss)}
  catch(e){msg('The substructure query is not valid, so it is being ignored. '+(e&&e.message||''));return}
  const hit=new Set();let t0=performance.now();
  for(let i=0;i<rs.length;i++){
    if(tok!==subTok||rows!==rs)return;
    const r=rs[i];
    try{if(subTest(T,OCL.Molecule.fromSmiles(r.smi)))hit.add(r.i)}catch(e){}
    if(performance.now()-t0>40){msg('Substructure search… '+i+' of '+rs.length);await tick();t0=performance.now()}
  }
  if(tok!==subTok)return;
  subHit=hit;msg('');refresh();
}
$('qmode').addEventListener('change',()=>{$('simc').hidden=$('qmode').value!=='sim';if(window.syncHl)syncHl();refresh()});
function syncSim(){const m=$('smeth').value;$('smet').disabled=m==='desc'||m==='mcs';$('tvc').hidden=m==='desc'||m==='mcs'||$('smet').value!=='tver'}
$('smeth').addEventListener('change',()=>{syncSim();refresh()});
$('smet').addEventListener('change',()=>{syncSim();refresh()});
$('tvA').addEventListener('change',refresh);$('tvB').addEventListener('change',refresh);
$('thr').addEventListener('input',()=>{$('thv').textContent=(+$('thr').value).toFixed(2);refresh()});
