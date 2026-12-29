/* MolTable: Scaffold search, scaffold tree, mini-map, scaffold table and diversity summary.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- scaffold search (Bemis-Murcko) ---------- */
let scafDone=false,scafSel='',scafBusy=false;
function scafKeep(g){
  const n=g.n,deg=g.adj.map(a=>a.length),core=new Array(n).fill(true),q=[];
  for(let i=0;i<n;i++)if(deg[i]<=1)q.push(i);
  while(q.length){const i=q.pop();if(!core[i])continue;core[i]=false;for(const[j]of g.adj[i])if(core[j]&&--deg[j]<=1)q.push(j)}
  const keep=core.slice();
  for(let i=0;i<n;i++)if(!core[i])for(const[j,t]of g.adj[i])if(core[j]&&t===2)keep[i]=true;
  return keep;
}
function scafSmi(smi){
  const m=OCL.Molecule.fromSmiles(smi),g=graph(m),keep=scafKeep(g);
  if(!keep.some(Boolean))return '';
  for(let i=g.n-1;i>=0;i--)if(!keep[i])m.deleteAtom(i);
  try{m.stripStereoInformation()}catch(e){}
  return m.toSmiles();
}
async function buildScaf(){
  if(scafBusy)return;scafBusy=true;const rs=rows;
  for(let i=0;i<rs.length;i++){
    if(rows!==rs){scafBusy=false;return}
    const r=rs[i];if(r.scaf==null){try{r.scaf=scafSmi(r.smi)}catch(e){r.scaf=''}}
    if(i%100==99){msg('Finding scaffolds… '+(i+1)+' of '+rs.length);await new Promise(x=>setTimeout(x))}
  }
  scafBusy=false;scafDone=true;msg('');listScaf();refresh();
}
function listScaf(){
  const c=new Map();let none=0;
  for(const r of rows){if(!r.scaf){none++;continue}c.set(r.scaf,(c.get(r.scaf)||0)+1)}
  const top=[...c].sort((a,b)=>b[1]-a[1]).slice(0,12);
  $('scaflist').innerHTML=top.map(([s,n])=>{let v='';try{v=OCL.Molecule.fromSmiles(s).toSVG(110,76)}catch(e){}return `<button class="sc" data-s="${esc(s)}" title="${esc(s)}">${v}<b>${n}</b></button>`}).join('')
    +`<p class="hint" style="grid-column:1/-1">${c.size} distinct scaffolds, ${none} compounds without a ring scaffold. Click one to filter.</p>`;
  markScaf();
}
function markScaf(){
  $('bScafClr').hidden=!scafSel;
  document.querySelectorAll('.sc').forEach(b=>b.classList.toggle('on',b.dataset.s===scafSel));
}
$('bScaf').onclick=()=>{if(!rows.length){msg('Load compounds first.');return}scafDone?listScaf():buildScaf()};
$('bScafClr').onclick=()=>{scafSel='';refresh()};
$('scaflist').addEventListener('click',e=>{const b=e.target.closest('.sc');if(!b)return;scafSel=scafSel===b.dataset.s?'':b.dataset.s;refresh()});

/* ---------- scaffold tree (radial, Scaffold Hunter style) ---------- */
/* smallest set of smallest rings, from the atom graph made by graph() */
function sssr(g){
  const n=g.n,bid=new Map(),el=[];
  for(let i=0;i<n;i++)for(const[j]of g.adj[i])if(i<j){bid.set(i*n+j,el.length);el.push([i,j])}
  const bi=(a,b)=>bid.get(a<b?a*n+b:b*n+a),nb=el.length;
  const comp=new Array(n).fill(-1);let nc=0;
  for(let s=0;s<n;s++)if(comp[s]<0){const q=[s];comp[s]=nc;while(q.length){const u=q.pop();for(const[v]of g.adj[u])if(comp[v]<0){comp[v]=nc;q.push(v)}}nc++}
  const need=nb-n+nc;if(need<=0)return[];
  const cands=new Map();
  for(let b=0;b<nb;b++){
    const u=el[b][0],v=el[b][1],prev=new Array(n).fill(-2);prev[u]=-1;const q=[u];let found=false;
    for(let h=0;h<q.length&&!found;h++){const x=q[h];
      for(const[y]of g.adj[x]){if(x===u&&y===v)continue;if(prev[y]!==-2)continue;prev[y]=x;if(y===v){found=true;break}q.push(y)}}
    if(!found)continue;
    const at=[];for(let x=v;x!==-1;x=prev[x])at.push(x);
    const key=at.slice().sort((a,c)=>a-c).join(',');if(!cands.has(key))cands.set(key,at);
  }
  const W=(nb+31)>>5,basis=[],rings=[];
  for(const at of[...cands.values()].sort((a,b)=>a.length-b.length)){
    const w=new Uint32Array(W);
    for(let k=0;k<at.length;k++){const b=bi(at[k],at[(k+1)%at.length]);w[b>>5]^=1<<(b&31)}
    for(const[p,row]of basis)if((w[p>>5]>>>(p&31))&1)for(let k=0;k<W;k++)w[k]^=row[k];
    let p=-1;for(let k=0;k<nb;k++)if((w[k>>5]>>>(k&31))&1){p=k;break}
    if(p<0)continue;basis.push([p,w]);rings.push(at);if(rings.length>=need)break;
  }
  return rings;
}
/* every way to remove one terminal ring from a scaffold graph: returns {ring,keep[]} sorted by priority */
function ringCands(g,scafKeep){
  const rings=sssr(g);if(rings.length<2)return{rings:rings.length,c:[]};
  const cnt=new Array(g.n).fill(0);for(const r of rings)for(const a of r)cnt[a]++;
  const c=[];
  for(const r of rings){
    const drop=new Array(g.n).fill(false);let any=false;
    for(const a of r)if(cnt[a]===1){drop[a]=true;any=true}
    if(!any)continue;
    const idx=new Array(g.n).fill(-1);let k=0;for(let i=0;i<g.n;i++)if(!drop[i])idx[i]=k++;
    const adj=[];for(let i=0;i<g.n;i++)if(!drop[i])adj.push(g.adj[i].filter(([j])=>!drop[j]).map(([j,t])=>[idx[j],t]));
    const kp=scafKeep({n:k,adj}),keepAt=new Array(g.n).fill(false);let tot=0,first=-1;
    for(let i=0;i<g.n;i++)if(idx[i]>=0&&kp[idx[i]]){keepAt[i]=true;tot++;if(first<0)first=i}
    if(!tot)continue;
    const seen=new Set([first]),q=[first];
    while(q.length){const u=q.pop();for(const[v]of g.adj[u])if(keepAt[v]&&!seen.has(v)){seen.add(v);q.push(v)}}
    if(seen.size!==tot)continue;               /* not a terminal ring: removing it splits the scaffold */
    c.push({ring:r,keep:keepAt,
      key:[(r.length===5||r.length===6)?1:0,r.every(a=>g.ar[a])?1:0,r.some(a=>g.z[a]!==6)?1:0,-r.length,-tot]});
  }
  c.sort((a,b)=>{for(let i=0;i<a.key.length;i++)if(a.key[i]!==b.key[i])return a.key[i]-b.key[i];return 0});
  return{rings:rings.length,c};
}

const spCache=new Map();
/* parent scaffold = the scaffold with one terminal ring removed (simplified Schuffenhauer-style priorities) */
function scafParent(smi){
  if(spCache.has(smi))return spCache.get(smi);
  let res='';
  try{
    const m=OCL.Molecule.fromSmiles(smi),g=graph(m),rc=ringCands(g,scafKeep);
    if(rc.c.length){
      const k0=rc.c[0].key;let best='';
      for(const x of rc.c){
        if(!x.key.every((v,i)=>v===k0[i]))break;
        const m2=OCL.Molecule.fromSmiles(smi);
        for(let i=g.n-1;i>=0;i--)if(!x.keep[i])m2.deleteAtom(i);
        const s=m2.toSmiles();if(s&&(!best||s<best))best=s;
      }
      res=best;
    }
  }catch(e){res=''}
  spCache.set(smi,res);return res;
}
const ST={tok:0,root:null,nodes:null,none:0,inc:null,list:[],sel:new Set(),exp:new Set(),force:new Set(),sforce:new Set(),subm:null,subc:0,ncol:new Map(),half:0,mp:false,divOn:false,gs:new Set(),gsort:'',gpin:null,gmap:new Map(),fq:'',fi:0,gn:40,gk:'',raf:0,last:null,hover:null,focus:null,lt:0,ln:null,v:{cx:0,cy:0,k:1},fk:1,R:0,img:new Map(),ptr:null};
const STW=104,STH=76,STGAP=STH+30,STC=['#2B4C7E','#2EC4B6','#EDBF9B','#FD7B41'];
function stColor(t){
  t=Math.max(0,Math.min(1,t));const p=t*(STC.length-1),i=Math.min(STC.length-2,Math.floor(p)),f=p-i,a=STC[i],b=STC[i+1];let o='#';
  for(let k=1;k<7;k+=2){const x=parseInt(a.substr(k,2),16),y=parseInt(b.substr(k,2),16);o+=Math.round(x+(y-x)*f).toString(16).padStart(2,'0')}
  return o;
}
function stLight(c){return(parseInt(c.substr(1,2),16)*299+parseInt(c.substr(3,2),16)*587+parseInt(c.substr(5,2),16)*114)/1000>140}
/* radial layout: angle from the number of leaves below a node, radius from the level, widened until neighbours do not overlap */
function stLayout(root,inc,W,GAP){
  const kids=n=>[...n.kids].filter(k=>inc.has(k)).sort((a,b)=>b.all.length-a.all.length||(a.smi<b.smi?-1:1));
  const lc=n=>{n.k=kids(n);n.lw=n.k.length?n.k.reduce((s,c)=>s+lc(c),0):1;return n.lw};
  lc(root);const byD=[];
  const ang=(n,a0,a1,d)=>{n.d=d;n.a=(a0+a1)/2;(byD[d]=byD[d]||[]).push(n);let a=a0;for(const c of n.k){const w=(a1-a0)*c.lw/n.lw;ang(c,a,a+w,d+1);a+=w}};
  ang(root,-Math.PI/2,1.5*Math.PI,0);
  root.r=0;root.x=0;root.y=0;let prev=0;const radii=[0];
  for(let d=1;d<byD.length;d++){
    const L=byD[d].slice().sort((a,b)=>a.a-b.a);let need=prev+GAP;
    if(L.length>1)for(let i=0;i<L.length;i++){
      const j=(i+1)%L.length;let da=L[j].a-L[i].a;if(j===0)da+=2*Math.PI;
      const s=Math.sin(Math.min(da,Math.PI)/2);if(s>1e-6)need=Math.max(need,W/(2*s));
    }
    for(const n of L){n.r=need;n.x=need*Math.cos(n.a);n.y=need*Math.sin(n.a)}
    radii.push(need);prev=need;
  }
  return{radii,levels:byD.length};
}
function stIn(n,top){for(let p=n;p;p=p.par)if(p===top)return true;return false}
function stPick(N,top){
  const cand=[...ST.nodes.values()].filter(n=>n.own.length&&stIn(n,top)).sort((a,b)=>b.own.length-a.own.length||(a.smi<b.smi?-1:1)).slice(0,N);
  const inc=new Set([top]);
  for(let n of cand)while(n&&!inc.has(n)){inc.add(n);n=n.par}
  for(let n of ST.force)if(stIn(n,top))while(n&&!inc.has(n)){inc.add(n);n=n.par}
  for(let n of ST.sforce)if(stIn(n,top))while(n&&!inc.has(n)){inc.add(n);n=n.par}
  for(const e of ST.exp){                      /* expanded scaffolds also show their own sub-scaffolds, most common first */
    if(!inc.has(e))continue;const q=[e];let added=0;
    for(let h=0;h<q.length&&added<40;h++){
      const ks=[...q[h].kids].sort((a,b)=>b.all.length-a.all.length||(a.smi<b.smi?-1:1));
      for(const c of ks){if(added>=40)break;if(!inc.has(c)){inc.add(c);added++}q.push(c)}
    }
  }
  return inc;
}
async function stBuild(rs,tok){
  const nodes=new Map(),root={smi:'',own:[],kids:new Set(),par:null,root:true};let none=0;
  const get=s=>{let n=nodes.get(s);if(!n){n={smi:s,own:[],kids:new Set(),par:undefined};nodes.set(s,n)}return n};
  for(const r of rs){if(r.scaf)get(r.scaf).own.push(r);else none++}
  let t0=performance.now();
  for(const n of nodes.values()){
    const p=scafParent(n.smi);
    if(p&&p!==n.smi){const pn=get(p);n.par=pn;pn.kids.add(n)}else{n.par=root;root.kids.add(n)}
    if(performance.now()-t0>40){$('stSt').textContent='Building the scaffold hierarchy… '+nodes.size.toLocaleString()+' scaffolds';await new Promise(x=>setTimeout(x));if(tok!==ST.tok)return false;t0=performance.now()}
  }
  const tot=n=>{const a=n.own.slice();for(const c of n.kids){for(const r of tot(c))a.push(r)}n.all=a;return a};
  tot(root);ST.nodes=nodes;ST.root=root;ST.none=none;return true;
}
const ST_INV='<defs><filter id="stinv" x="0" y="0" width="100%" height="100%" color-interpolation-filters="sRGB"><feColorMatrix type="matrix" values="0.482 -1.201 -0.121 0 0.92  -0.358 -0.361 -0.121 0 0.92  -0.358 -1.201 0.719 0 0.92  0 0 0 1 0"/></filter></defs>';
function stImg(smi,dark){
  const key=smi+(dark?'|d':'');let u=ST.img.get(key);
  if(u===undefined){
    try{
      let v=OCL.Molecule.fromSmiles(smi).toSVG(STW-8,STH-8);
      if(dark)v=v.replace(/(<svg[^>]*>)/,'$1'+ST_INV+'<g filter="url(#stinv)">').replace(/<\/svg>\s*$/,'</g></svg>');
      u='data:image/svg+xml;charset=utf-8,'+encodeURIComponent(v);
    }catch(e){u=''}
    ST.img.set(key,u);
  }
  return u;
}
function stFmt(x){return x==null?'–':Math.abs(x)>=1000?Math.round(x).toLocaleString():(+x.toPrecision(3)).toString()}
function stSvgStr(exp){
  ST.ncol=new Map();
  const list=ST.list,R=ST.R,half=R+STW/2+24,key=$('stCol').value;
  const cssv=getComputedStyle(document.documentElement),dark=!exp&&cssv.getPropertyValue('--inv').trim()!=='none',boxF=exp?'#fff':(cssv.getPropertyValue('--sf').trim()||'#242627'),edgeC=exp?'#fff':(cssv.getPropertyValue('--bg').trim()||'#1a1a1a');
  let mn=Infinity,mx=-Infinity;const val=new Map();
  for(const n of list){
    let v=null;
    if(!n.root){
      if(key==='n')v=Math.log10(n.all.length);
      else{let s=0,c=0;for(const r of n.all){const x=r.v[key];if(x!=null&&isFinite(x)){s+=x;c++}}v=c?s/c:null}
    }
    val.set(n,v);if(v!=null){if(v<mn)mn=v;if(v>mx)mx=v}
  }
  if(!isFinite(mn)){mn=0;mx=1}if(mx===mn)mx=mn+1e-9;
  const col=n=>{const v=val.get(n);return v==null?'#8a9298':stColor((v-mn)/(mx-mn))};
  const o=[];
  for(let d=1;d<ST.radii.length;d++){const r=ST.radii[d];o.push(`<circle r="${r.toFixed(1)}" fill="none" stroke="#8a9298" stroke-opacity=".28" stroke-dasharray="3 7"/><text x="0" y="${(-r-5).toFixed(1)}" text-anchor="middle" font-size="11" fill="#8a9298">level ${d}</text>`)}
  const maxN=Math.max(1,ST.root.all.length);
  const ix=new Map(list.map((n,i)=>[n,i]));
  for(const n of list)if(n.par&&ix.has(n.par))o.push(`<line data-e="${ix.get(n)}" x1="${n.par.x.toFixed(1)}" y1="${n.par.y.toFixed(1)}" x2="${n.x.toFixed(1)}" y2="${n.y.toFixed(1)}" stroke="#8a9298" stroke-opacity=".75" stroke-width="${(1.2+3*Math.sqrt(n.all.length/maxN)).toFixed(1)}" stroke-linecap="round"/>`);
  list.forEach((n,i)=>{
    const sx=n.x.toFixed(1),sy=n.y.toFixed(1);
    if(n.root){o.push(`<g data-n="${i}" transform="translate(${sx} ${sy})"><circle r="20" fill="#2EC4B6" stroke="${edgeC}" stroke-width="2"/><text y="4" text-anchor="middle" font-size="12" font-weight="700" fill="#14201f">${n.all.length.toLocaleString()}</text><title>All ${n.all.length.toLocaleString()} compounds with a ring scaffold</title></g>`);return}
    const c=col(n);ST.ncol.set(n,c);const tc=stLight(c)?'#14201f':'#fff',nm=n.all.length.toLocaleString();
    o.push(`<g data-n="${i}" transform="translate(${sx} ${sy})"${exp?'':' tabindex="0" role="button" style="cursor:pointer"'} aria-label="Scaffold with ${nm} compounds">`
      +`<rect class="ring" x="${-STW/2-6}" y="${-STH/2-6}" width="${STW+12}" height="${STH+12}" rx="12" fill="none" stroke="none"/>`
      +`<rect x="${-STW/2}" y="${-STH/2}" width="${STW}" height="${STH}" rx="8" fill="${boxF}" stroke="${c}" stroke-width="4"${n.own.length?'':' stroke-dasharray="6 4"'}/>`
      +`<image href="${stImg(n.smi,dark)}" x="${-STW/2+4}" y="${-STH/2+4}" width="${STW-8}" height="${STH-8}"/>`
      +`<circle cx="${STW/2}" cy="${-STH/2}" r="14" fill="${c}" stroke="${edgeC}" stroke-width="2"/><text x="${STW/2}" y="${-STH/2+4}" text-anchor="middle" font-size="${nm.length>3?9:11}" font-weight="700" fill="${tc}">${nm}</text>`
      +`<title>${esc(n.smi)}\n${nm} compounds including sub-scaffolds, ${n.own.length.toLocaleString()} with exactly this scaffold</title></g>`);
  });
  ST.leg={mn,mx,key};
  const bg=exp?`<rect x="${-half}" y="${-half}" width="${2*half}" height="${2*half}" fill="#fff"/>`:'';
  return{svg:`<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" ${exp?`viewBox="${-half} ${-half} ${2*half} ${2*half}" width="${Math.min(4000,Math.round(2*half))}" height="${Math.min(4000,Math.round(2*half))}"`:'id="stGraph" width="100%" height="100%" preserveAspectRatio="xMidYMid meet"'} font-family="system-ui,sans-serif">${bg}${o.join('')}</svg>`,half};
}
function stVB(){
  const b=$('stBox'),s=$('stGraph');if(!s)return;const w=b.clientWidth||800,h=b.clientHeight||500,v=ST.v;
  s.setAttribute('viewBox',(v.cx-w/2/v.k)+' '+(v.cy-h/2/v.k)+' '+(w/v.k)+' '+(h/v.k));
  stMapVp();
}
function stFit(){
  cancelAnimationFrame(ST.raf);const b=$('stBox'),w=b.clientWidth||800,h=b.clientHeight||500,half=ST.R+STW/2+24;
  ST.fk=Math.min(w,h)/(2*half);ST.v={cx:0,cy:0,k:ST.fk};stVB();
}
function stScope(){const top=ST.focus||ST.root;return[...ST.nodes.values()].filter(n=>n.own.length&&stIn(n,top)).length}
function stCam(t){
  cancelAnimationFrame(ST.raf);const v0={...ST.v},t0=performance.now();
  const step=now=>{const f=Math.min(1,(now-t0)/380),e=1-Math.pow(1-f,3);ST.v={cx:v0.cx+(t.cx-v0.cx)*e,cy:v0.cy+(t.cy-v0.cy)*e,k:v0.k*Math.pow(t.k/v0.k,e)};stVB();if(f<1)ST.raf=requestAnimationFrame(step)};
  ST.raf=requestAnimationFrame(step);
}
/* zoom onto a scaffold, its shown sub-scaffolds and its parent for context */
function stZoomTo(n){
  const b=$('stBox'),w=b.clientWidth||800,h=b.clientHeight||500,set=[n];
  if(n.par&&!n.par.root&&ST.inc&&ST.inc.has(n.par))set.push(n.par);
  const dn=m=>{for(const c of m.k||[]){set.push(c);dn(c)}};dn(n);
  let x0=1e9,x1=-1e9,y0=1e9,y1=-1e9;
  for(const m of set){x0=Math.min(x0,m.x-STW/2-16);x1=Math.max(x1,m.x+STW/2+16);y0=Math.min(y0,m.y-STH/2-16);y1=Math.max(y1,m.y+STH/2+16)}
  const k=Math.min(w/(x1-x0),h/(y1-y0),Math.min(w,h)/(STW*2.6),ST.fk*10);
  stCam({cx:(x0+x1)/2,cy:(y0+y1)/2,k:Math.max(k,ST.fk*.5)});
}
function stDraw(fit){
  if(!ST.root)return;
  const top=ST.focus||ST.root,inc=stPick(+$('stN').value,top);ST.inc=inc;
  const lay=stLayout(top,inc,STW+14,STGAP);ST.radii=lay.radii;
  ST.list=[];const walk=n=>{ST.list.push(n);for(const c of n.k)walk(c)};walk(top);
  ST.R=lay.radii[lay.radii.length-1]||0;
  for(const n of [...ST.sel])if(!inc.has(n))ST.sel.delete(n);
  if(ST.last&&!ST.sel.has(ST.last))ST.last=[...ST.sel].pop()||null;
  const r=stSvgStr(false);$('stBox').innerHTML=r.svg;
  if(fit)stFit();else stVB();
  const L=ST.leg,gr=[0,.33,.66,1].map(t=>stColor(t)).join(',');
  $('stLg').innerHTML=`<span class="stgr" style="background:linear-gradient(to right,${gr})"></span> ${L.key==='n'?'fewer':stFmt(L.mn)} → ${L.key==='n'?'more compounds (log scale)':stFmt(L.mx)+' (mean of '+esc(L.key)+')'}`;
  const shown=ST.list.filter(n=>n.own.length).length,all=stScope();
  $('stSt').textContent=`${shown.toLocaleString()} of ${all.toLocaleString()} scaffolds shown (most common first)`+(ST.focus?'':(ST.none?`, ${ST.none.toLocaleString()} compounds have no ring`:''))+(ST.subm?` · ${ST.subm.size.toLocaleString()} scaffold${ST.subm.size===1?'':'s'} contain the substructure (${ST.subc.toLocaleString()} compounds)`:'');
  $('stBack').hidden=!ST.focus;
  stMapDraw();stMark();stInfo();
}
/* highlight the lineage (ancestors and descendants) of the hovered or last picked scaffold, without redrawing */
function stMark(){
  const g=$('stGraph');if(!g)return;
  const t=ST.hover||(ST.sel.size?ST.last:null),lin=new Set();
  if(t){for(let n=t;n;n=n.par)lin.add(n);const dn=n=>{for(const c of n.k||[]){lin.add(c);dn(c)}};dn(t)}
  $('stBox').classList.toggle('hl',!!t);$('stBox').classList.toggle('hs',!!ST.subm);
  g.querySelectorAll('[data-n]').forEach(e=>{const n=ST.list[+e.dataset.n];e.classList.toggle('lin',lin.has(n));e.classList.toggle('sel',ST.sel.has(n));e.classList.toggle('sub',!!ST.subm&&ST.subm.has(n))});
  g.querySelectorAll('line').forEach(e=>e.classList.toggle('lin',lin.has(ST.list[+e.dataset.e])));
}
function stRows(ns,exact){const m=new Map();for(const n of ns)for(const r of(exact?n.own:n.all))m.set(r.i,r);return[...m.values()]}
function stMean(rs,key){let s=0,c=0;for(const r of rs){const x=r.v[key];if(x!=null&&isFinite(x)){s+=x;c++}}return c?s/c:null}
function stGalRender(ns){
  const g=$('stGal'),was=!g.hidden;
  if(!ns.length){g.hidden=true;g.innerHTML='';ST.gk='';if(was)stVB();return}
  const k=ns.map(n=>n.smi).join('\n'),same=k===ST.gk,top=same?g.scrollTop:0;
  if(!same){ST.gk=k;ST.gn=40}
  const col=$('stCol').value,isn=col!=='n',rs=stRows(ns,false);
  if(ST.gsort==='name')rs.sort((a,b)=>String(a.name).localeCompare(String(b.name)));
  else if(isn&&(ST.gsort==='hi'||ST.gsort==='lo')){const d=ST.gsort==='hi'?-1:1;rs.sort((a,b)=>{const x=a.v[col],y=b.v[col];if(x==null)return 1;if(y==null)return-1;return(x-y)*d})}
  if(ST.gpin!=null){const i=rs.findIndex(r=>r.i===ST.gpin);if(i>0)rs.unshift(rs.splice(i,1)[0])}
  ST.gmap=new Map(rs.map(r=>[r.i,r]));
  const show=rs.slice(0,ST.gn),nc=ST.gs.size;
  g.hidden=false;
  g.innerHTML=`<div class="stgh"><b>${rs.length.toLocaleString()} compound${rs.length===1?'':'s'}</b> in ${ns.length>1?ns.length+' picked scaffolds':'this branch'} · click to choose</div>`
    +`<div class="stgc"><select id="stSort" aria-label="Sort molecules"><option value="">Table order</option><option value="name">Name A–Z</option>`+(isn?`<option value="hi">Highest ${esc(col)} first</option><option value="lo">Lowest ${esc(col)} first</option>`:'')+'</select>'
    +(nc?`<button class="p" id="stChosen">Show ${nc} chosen in table</button><button id="stChClr">Clear</button>`:'')+'</div><div class="stg">'
    +show.map(r=>{const v=isn&&r.v[col]!=null?`<span>${esc(col)} ${stFmt(r.v[col])}</span>`:'';return`<div class="stcard${ST.gs.has(r.i)?' on':''}${r.i===ST.gpin?' pin':''}" data-i="${r.i}" title="${esc(r.name+'\n'+r.smi)}">${thumb(r)}<span>${esc(r.name)}</span>${v}</div>`}).join('')
    +'</div>'+(rs.length>show.length?`<button id="stMore" style="margin-top:8px;width:100%">Show ${Math.min(40,rs.length-show.length)} more (${(rs.length-show.length).toLocaleString()} left)</button>`:'');
  const so=$('stSort');so.value=[...so.options].some(o=>o.value===ST.gsort)?ST.gsort:'';
  g.scrollTop=top;if(!was)stVB();
}
/* light up the scaffold a hovered molecule belongs to */
function stGHov(n){
  const g=$('stGraph');if(!g)return;
  g.querySelectorAll('.hov').forEach(e=>e.classList.remove('hov'));
  if(n){const i=ST.list.indexOf(n),e=i>=0&&g.querySelector('[data-n="'+i+'"]');if(e)e.classList.add('hov')}
}
/* find a compound by name or SMILES, open its scaffold and pin it to the top of the panel; Enter again goes to the next match */
function stFind(){
  if(!ST.root)return;const raw=$('stFind').value.trim(),q=raw.toLowerCase();if(!q)return;
  const ms=ST.root.all.filter(r=>String(r.name).toLowerCase().includes(q)||String(r.smi).toLowerCase().includes(q));
  if(!ms.length){$('stSt').textContent='No compound matches “'+raw+'”';return}
  ST.fi=q===ST.fq?(ST.fi+1)%ms.length:0;ST.fq=q;
  const r=ms[ST.fi],n=ST.nodes.get(r.scaf);if(!n)return;
  if(ST.focus&&!stIn(n,ST.focus))ST.focus=null;
  ST.force.add(n);ST.exp.add(n);ST.sel=new Set([n]);ST.last=n;ST.gpin=r.i;
  stDraw(false);stZoomTo(n);
  $('stSt').textContent='Match '+(ST.fi+1)+' of '+ms.length+': '+r.name;
}
function stInfo(){
  const el=$('stInfo'),ns=[...ST.sel],key=$('stCol').value;
  if(!ns.length){stGalRender([]);el.innerHTML='<p class="hint" style="margin:0">Hover a scaffold to light up its lineage. Click one to pick it: its sub-scaffolds open up, the view zooms to it and all its molecules are listed on the right (click molecules there to choose some, or type a name above to find one; the substructure box lights up every scaffold containing a ring or group; Diversity summarises the whole set), Ctrl or Shift+click to pick several, double-click to make it the centre of the tree. Scroll to zoom, drag to move. The centre joins all branches and each step outward adds one ring. Dashed frames are intermediate scaffolds that no compound has exactly. Rings are removed in a simplified priority: unusual ring sizes first, then non-aromatic rings, then rings without heteroatoms.</p>';return}
  stGalRender(ns);const all=stRows(ns,false),mean=key!=='n'?stMean(all,key):null,ms=mean!=null?` · mean ${esc(key)} ${stFmt(mean)}`:'';
  if(ns.length===1){
    const n=ns[0];
    el.innerHTML=`<div class="stsm" title="${esc(n.smi)}">${esc(n.smi)}</div><div>${n.all.length.toLocaleString()} compounds including sub-scaffolds · ${n.own.length.toLocaleString()} with exactly this scaffold · level ${n.d}${ms}</div>`
      +`<div class="row" style="margin:6px 0 0"><button class="p" id="stAll">Show these ${n.all.length.toLocaleString()} compounds in the table</button>`+(n.own.length&&n.own.length!==n.all.length?`<button id="stOwn">Only the ${n.own.length.toLocaleString()} with exactly this scaffold</button>`:'')+'<button id="stZoom">Zoom into this branch</button><button id="stNone">Clear selection</button></div>';
  }else{
    el.innerHTML=`<div>${ns.length} scaffolds picked · ${all.length.toLocaleString()} different compounds${ms}</div>`
      +`<div class="row" style="margin:6px 0 0"><button class="p" id="stAll">Show these ${all.length.toLocaleString()} compounds in the table</button>`+'<button id="stNone">Clear selection</button></div>';
  }
}
function stShow(rs){sel=new Set(rs.map(r=>r.i));$('onlySel').checked=true;$('stdlg').close();refresh()}
function stSetFocus(n){
  ST.focus=n&&!n.root?n:null;ST.exp=new Set();ST.force=new Set();ST.sel=new Set();ST.last=null;ST.hover=null;
  const N=$('stN'),have=stScope();N.max=Math.max(5,Math.min(200,have));N.min=Math.min(5,+N.max);N.value=Math.min(40,+N.max);$('stNv').textContent=N.value;
  stDraw(true);
}
/* ---------- mini-map ---------- */
function stMapDraw(){
  const w=$('stMapW');
  if(ST.list.length<4){w.hidden=true;w.innerHTML='';return}
  const half=ST.R+STW/2+24,o=[];ST.half=half;
  for(let d=1;d<ST.radii.length;d++)o.push(`<circle r="${ST.radii[d].toFixed(0)}" fill="none" stroke="#8a9298" stroke-opacity=".35" stroke-width="${(half/70).toFixed(1)}"/>`);
  for(const n of ST.list)if(n.par&&ST.inc.has(n.par)&&ST.list.includes(n.par))o.push(`<line x1="${n.par.x.toFixed(0)}" y1="${n.par.y.toFixed(0)}" x2="${n.x.toFixed(0)}" y2="${n.y.toFixed(0)}" stroke="#8a9298" stroke-opacity=".6" stroke-width="${(half/90).toFixed(1)}"/>`);
  const r=half/26;
  for(const n of ST.list)o.push(`<circle cx="${n.x.toFixed(0)}" cy="${n.y.toFixed(0)}" r="${n.root?r*1.4:r}" fill="${n.root?'#2EC4B6':(ST.ncol.get(n)||'#8a9298')}"/>`);
  w.innerHTML=`<svg viewBox="${-half} ${-half} ${2*half} ${2*half}" preserveAspectRatio="xMidYMid meet" aria-hidden="true">${o.join('')}<rect id="stMapVp" fill="#FD7B41" fill-opacity=".12" stroke="#FD7B41" stroke-width="${(half/45).toFixed(1)}"/></svg>`;
  stMapVp();
}
function stMapVp(){
  const w=$('stMapW'),r=$('stMapVp');if(!w||!r||ST.list.length<4)return;
  const b=$('stBox'),cw=b.clientWidth||800,ch=b.clientHeight||500,v=ST.v;
  w.hidden=!(v.k>ST.fk*1.2);
  r.setAttribute('x',v.cx-cw/2/v.k);r.setAttribute('y',v.cy-ch/2/v.k);r.setAttribute('width',cw/v.k);r.setAttribute('height',ch/v.k);
}

/* ---------- highlight scaffolds that contain a substructure ---------- */
async function stSubRun(){
  if(!ST.root)return;const q=$('stSub').value.trim(),tok=ST.tok;
  if(!q){ST.subm=null;ST.subc=0;ST.sforce=new Set();$('stSubGo').hidden=true;stDraw(false);return}
  let S;
  try{const f=OCL.Molecule.fromSmiles(q);f.setFragment(true);S=new OCL.SSSearcher();S.setFragment(f)}
  catch(e){$('stSt').textContent='That substructure is not a valid SMILES.';return}
  const hit=new Set();let t0=performance.now();
  for(const n of ST.nodes.values()){
    try{S.setMolecule(OCL.Molecule.fromSmiles(n.smi));if(S.isFragmentInMolecule())hit.add(n)}catch(e){}
    if(performance.now()-t0>40){$('stSt').textContent='Searching '+ST.nodes.size.toLocaleString()+' scaffolds…';await new Promise(x=>setTimeout(x));if(tok!==ST.tok)return;t0=performance.now()}
  }
  const own=[];for(const n of hit)for(const r of n.own)own.push(r);
  ST.subm=hit;ST.subc=own.length;ST.subRows=own;
  ST.sforce=new Set([...hit].filter(n=>n.own.length).sort((a,b)=>b.own.length-a.own.length||(a.smi<b.smi?-1:1)).slice(0,40));
  const go=$('stSubGo');go.hidden=!own.length;go.textContent='Show '+own.length.toLocaleString()+' matching in table';
  stDraw(false);
}

/* ---------- scaffold table (CSV) ---------- */
function stCsvSave(){
  if(!ST.root||!ST.nodes)return;
  const cols=num.filter(c=>c[0]!=='sim'),lvl=n=>{let k=0;for(let p=n;p&&!p.root;p=p.par)k++;return k};
  const h=['scaffold_smiles','level','parent_smiles','compounds_exact','compounds_with_sub_scaffolds','direct_sub_scaffolds'];
  if(ST.subm)h.push('contains_substructure');
  for(const c of cols)h.push(c[1]+' mean',c[1]+' min',c[1]+' max');
  const rs=[...ST.nodes.values()].sort((a,b)=>b.all.length-a.all.length||(a.smi<b.smi?-1:1)).map(n=>{
    const r=[n.smi,lvl(n),n.par&&!n.par.root?n.par.smi:'',n.own.length,n.all.length,n.kids.size];
    if(ST.subm)r.push(ST.subm.has(n)?'yes':'no');
    for(const c of cols){
      let t=0,k=0,mn=Infinity,mx=-Infinity;
      for(const x of n.all){const v=x.v[c[0]];if(v!=null&&isFinite(v)){t+=v;k++;if(v<mn)mn=v;if(v>mx)mx=v}}
      r.push(k?+(t/k).toPrecision(6):'',k?mn:'',k?mx:'');
    }
    return r;
  });
  dlCsv(toCsv(h,rs),'moltable-scaffolds.csv');
}

/* ---------- scaffold diversity summary ---------- */
function stDiv(){
  const g=$('stDiv');if(g.hidden||!ST.root||!ST.nodes)return;
  const ns=[...ST.nodes.values()].filter(n=>n.own.length).sort((a,b)=>b.own.length-a.own.length||(a.smi<b.smi?-1:1));
  const S=ns.length,N=ns.reduce((t,n)=>t+n.own.length,0);
  if(!S){g.innerHTML='<p class="hint" style="margin:0">No ring scaffolds to summarise.</p>';return}
  let cum=0,c50=0,c90=0;const pts=[[0,0]];
  ns.forEach((n,i)=>{cum+=n.own.length;pts.push([(i+1)/S,cum/N]);if(!c50&&cum>=.5*N)c50=i+1;if(!c90&&cum>=.9*N)c90=i+1});
  let auc=0;for(let i=1;i<pts.length;i++)auc+=(pts[i][0]-pts[i-1][0])*(pts[i][1]+pts[i-1][1])/2;
  const single=ns.filter(n=>n.own.length===1).length,pc=(a,b)=>(100*a/b).toFixed(a/b<.1?1:0)+'%';
  const W=280,H=170,ml=34,mr=8,mt=8,mb=26,pw=W-ml-mr,ph=H-mt-mb,X=x=>ml+x*pw,Y=y=>mt+(1-y)*ph;
  const step=Math.max(1,Math.floor(pts.length/300)),dp=pts.filter((_,i)=>i%step===0||i===pts.length-1);
  const line=dp.map(([x,y])=>X(x).toFixed(1)+','+Y(y).toFixed(1)).join(' ');
  const svg=`<svg viewBox="0 0 ${W} ${H}" width="100%" role="img" aria-label="Cumulative scaffold frequency curve, area ${auc.toFixed(2)}" style="display:block;margin:4px 0">`
    +`<rect x="${ml}" y="${mt}" width="${pw}" height="${ph}" fill="none" style="stroke:var(--ln)"/>`
    +`<line x1="${X(0)}" y1="${Y(0)}" x2="${X(1)}" y2="${Y(1)}" stroke-dasharray="4 4" style="stroke:var(--mut)" stroke-opacity=".6"/>`
    +`<polygon points="${X(0)},${Y(0)} ${line} ${X(1)},${Y(0)}" style="fill:var(--ac)" fill-opacity=".18"/><polyline points="${line}" fill="none" style="stroke:var(--ac)" stroke-width="2"/>`
    +[0,.5,1].map(v=>`<text x="${ml-4}" y="${Y(v)+3}" text-anchor="end" font-size="9" style="fill:var(--mut)">${v*100}%</text><text x="${X(v)}" y="${H-12}" text-anchor="middle" font-size="9" style="fill:var(--mut)">${v*100}%</text>`).join('')
    +`<text x="${ml+pw/2}" y="${H-1}" text-anchor="middle" font-size="9" style="fill:var(--mut)">scaffolds, most common first</text></svg>`;
  const top=ns.slice(0,5).map(n=>{let v='';try{v=OCL.Molecule.fromSmiles(n.smi).toSVG(76,54)}catch(e){}return`<div title="${esc(n.smi)}">${v}<b>${n.own.length.toLocaleString()}</b></div>`}).join('');
  g.innerHTML=`<div class="stgh"><b>Scaffold diversity</b> · ${N.toLocaleString()} compounds in the tree</div>`
    +`<div class="stdk"><span>Compounds with a ring scaffold</span><b>${N.toLocaleString()}</b>`+(ST.none?`<span>Compounds without a ring</span><b>${ST.none.toLocaleString()}</b>`:'')
    +`<span>Unique scaffolds</span><b>${S.toLocaleString()}</b><span>Scaffolds per compound</span><b>${(S/N).toFixed(2)}</b>`
    +`<span>Singletons (one compound)</span><b>${single.toLocaleString()} (${pc(single,S)})</b>`
    +`<span>Scaffolds covering 50% of compounds</span><b>${c50.toLocaleString()} (${pc(c50,S)})</b><span>Scaffolds covering 90% of compounds</span><b>${c90.toLocaleString()} (${pc(c90,S)})</b>`
    +`<span>Curve area (1 = few scaffolds dominate)</span><b>${auc.toFixed(2)}</b><span>Largest scaffold</span><b>${ns[0].own.length.toLocaleString()} (${pc(ns[0].own.length,N)})</b></div>`
    +svg+`<p class="hint" style="margin:4px 0">The closer the curve hugs the top-left, the fewer scaffolds account for most compounds. The dashed line is a library with every compound on its own scaffold.</p>`
    +`<div class="stgh" style="margin-top:6px">Most common scaffolds</div><div class="stdt">${top}</div>`;
}
async function stOpen(){
  if(!rows.length){msg('Load compounds first.');return}
  if(!scafDone){if(scafBusy){msg('Scaffolds are still being found. Try again in a moment.');return}await buildScaf();if(!scafDone)return}
  const rs=view.slice();if(!rs.length){msg('No compounds in the current table view.');return}
  const d=$('stdlg'),tok=++ST.tok;ST.sel=new Set();ST.last=null;ST.hover=null;ST.focus=null;ST.exp=new Set();ST.force=new Set();ST.root=null;$('stBack').hidden=true;
  $('stCol').innerHTML='<option value="n">Compounds per scaffold</option>'+num.filter(c=>c[0]!=='sim').map(c=>`<option value="${esc(c[0])}">Mean ${esc(c[1])}</option>`).join('');
  $('stBox').innerHTML='';$('stGal').hidden=true;$('stGal').innerHTML='';ST.gk='';ST.gs=new Set();ST.gpin=null;ST.fq='';$('stFind').value='';$('stSub').value='';ST.subm=null;ST.subc=0;ST.sforce=new Set();$('stSubGo').hidden=true;$('stMapW').hidden=true;$('stLg').textContent='';$('stSt').textContent='Building the scaffold hierarchy…';$('stInfo').innerHTML='';
  if(!d.open)d.showModal();
  const ok=await stBuild(rs,tok);if(!ok||tok!==ST.tok)return;
  const have=[...ST.nodes.values()].filter(n=>n.own.length).length;
  if(!have){$('stSt').textContent='None of these compounds has a ring scaffold.';return}
  const N=$('stN');N.max=Math.max(5,Math.min(200,have));N.min=Math.min(5,+N.max);N.value=Math.min(40,+N.max);$('stNv').textContent=N.value;
  stDraw(true);stDiv();
}
$('bStree').onclick=stOpen;
$('stX').onclick=()=>$('stdlg').close();
$('stReset').onclick=()=>{scafSel='';clusSel=0;alertSel='';sel=new Set();$('bClr').onclick();stOpen()};
$('stdlg').addEventListener('close',()=>{ST.tok++;ST.root=null;ST.nodes=null;ST.list=[];ST.sel=new Set();ST.last=null;ST.hover=null;ST.focus=null;ST.exp=new Set();ST.force=new Set();ST.img.clear();ST.gk='';ST.gs=new Set();ST.gpin=null;ST.subm=null;ST.sforce=new Set();ST.divOn=false;$('stDiv').hidden=true;$('stDivB').setAttribute('aria-pressed','false');$('stMapW').hidden=true;$('stGal').hidden=true;$('stGal').innerHTML='';$('stBox').innerHTML=''});
$('stN').addEventListener('input',()=>{$('stNv').textContent=$('stN').value;stDraw(false)});
$('stCol').addEventListener('change',()=>stDraw(false));
$('stFit').onclick=stFit;
function stZoom(f){cancelAnimationFrame(ST.raf);const v=ST.v;v.k=Math.min(ST.fk*20,Math.max(ST.fk*.3,v.k*f));stVB()}
$('stIn').onclick=()=>stZoom(1.4);$('stOut').onclick=()=>stZoom(1/1.4);
function stPng(){
  if(!ST.root)return;const r=stSvgStr(true),W=Math.min(4000,Math.round(2*r.half)),k=W>2200?1:2,img=new Image();
  img.onload=()=>{try{const c=document.createElement('canvas');c.width=c.height=W*k;c.getContext('2d').drawImage(img,0,0,c.width,c.height);c.toBlob(b=>{if(b)dl(b,'moltable-scaffold-tree.png');else msg('Could not make the PNG. Use Save SVG instead.')})}catch(e){msg('Could not make the PNG. Use Save SVG instead.')}};
  img.onerror=()=>msg('Could not make the PNG. Use Save SVG instead.');
  img.src='data:image/svg+xml;charset=utf-8,'+encodeURIComponent(r.svg);
}
$('stSvg').onclick=()=>{if(!ST.root)return;dl(new Blob([stSvgStr(true).svg],{type:'image/svg+xml'}),'moltable-scaffold-tree.svg')};
$('stPng').onclick=stPng;
$('stBack').onclick=()=>stSetFocus(null);
$('stGal').addEventListener('click',e=>{
  const t=e.target,c=t.closest&&t.closest('.stcard');
  if(t.id==='stMore'){ST.gn+=40;stGalRender([...ST.sel])}
  else if(t.id==='stChosen')stShow(rows.filter(r=>ST.gs.has(r.i)));
  else if(t.id==='stChClr'){ST.gs=new Set();stGalRender([...ST.sel])}
  else if(c){const i=+c.dataset.i;if(ST.gs.has(i))ST.gs.delete(i);else ST.gs.add(i);stGalRender([...ST.sel])}
});
$('stGal').addEventListener('change',e=>{if(e.target.id==='stSort'){ST.gsort=e.target.value;stGalRender([...ST.sel]);$('stGal').scrollTop=0}});
$('stGal').addEventListener('pointerover',e=>{
  const c=e.target.closest&&e.target.closest('.stcard');if(!c){stGHov(null);return}
  const r=ST.gmap.get(+c.dataset.i);let n=r&&ST.nodes.get(r.scaf);
  while(n&&ST.inc&&!ST.inc.has(n))n=n.par;stGHov(n&&!n.root?n:null);
});
$('stGal').addEventListener('pointerleave',()=>stGHov(null));
$('stSub').addEventListener('keydown',e=>{if(e.key==='Enter'){e.preventDefault();stSubRun()}});
$('stSub').addEventListener('search',()=>{if(!$('stSub').value.trim())stSubRun()});
$('stSubGo').onclick=()=>{if(ST.subRows&&ST.subRows.length)stShow(ST.subRows)};
$('stCsv').onclick=stCsvSave;
$('stDivB').onclick=()=>{
  ST.divOn=!ST.divOn;const g=$('stDiv');g.hidden=!ST.divOn;$('stDivB').setAttribute('aria-pressed',String(ST.divOn));
  if(ST.divOn)stDiv();stVB();
};
{const w=$('stMapW'),mv=e=>{const r=w.getBoundingClientRect();ST.v.cx=((e.clientX-r.left)/r.width*2-1)*ST.half;ST.v.cy=((e.clientY-r.top)/r.height*2-1)*ST.half;stVB()};
 w.addEventListener('pointerdown',e=>{cancelAnimationFrame(ST.raf);w.setPointerCapture(e.pointerId);ST.mp=true;mv(e);e.stopPropagation()});
 w.addEventListener('pointermove',e=>{if(ST.mp)mv(e)});
 w.addEventListener('pointerup',()=>{ST.mp=false});w.addEventListener('pointercancel',()=>{ST.mp=false});}
$('stFind').addEventListener('keydown',e=>{if(e.key==='Enter'){e.preventDefault();stFind()}});
$('stInfo').addEventListener('click',e=>{
  const ns=[...ST.sel];if(!ns.length)return;
  if(e.target.id==='stAll')stShow(stRows(ns,false));
  else if(e.target.id==='stOwn')stShow(stRows(ns,true));
  else if(e.target.id==='stZoom')stSetFocus(ns[0]);
  else if(e.target.id==='stNone'){ST.sel=new Set();ST.last=null;stMark();stInfo()}
});
{const b=$('stBox');
 const pick=t=>{const g=t&&t.closest&&t.closest('[data-n]');return g?ST.list[+g.dataset.n]:null};
 const choose=(n,multi)=>{
   ST.gpin=null;
   if(!n||n.root){if(!multi){ST.sel=new Set();ST.last=null}}
   else if(multi){if(ST.sel.has(n)){ST.sel.delete(n);ST.last=[...ST.sel].pop()||null}else{ST.sel.add(n);ST.last=n}}
   else if(ST.sel.size===1&&ST.sel.has(n)){ST.sel=new Set();ST.last=null;if(ST.exp.delete(n)){stDraw(false);return}}
   else{ST.sel=new Set([n]);ST.last=n;ST.exp.add(n);stDraw(false);stZoomTo(n);return}
   stMark();stInfo();
 };
 b.addEventListener('wheel',e=>{e.preventDefault();cancelAnimationFrame(ST.raf);const r=b.getBoundingClientRect(),px=e.clientX-r.left-r.width/2,py=e.clientY-r.top-r.height/2,v=ST.v,wx=v.cx+px/v.k,wy=v.cy+py/v.k,nk=Math.min(ST.fk*20,Math.max(ST.fk*.3,v.k*Math.exp(-e.deltaY*.0015)));v.k=nk;v.cx=wx-px/nk;v.cy=wy-py/nk;stVB()},{passive:false});
 b.addEventListener('pointerdown',e=>{if(e.button!==0)return;cancelAnimationFrame(ST.raf);b.setPointerCapture(e.pointerId);ST.ptr={x:e.clientX,y:e.clientY,cx:ST.v.cx,cy:ST.v.cy,moved:false,n:pick(e.target)};b.classList.add('pan')});
 b.addEventListener('pointermove',e=>{
   const p=ST.ptr;
   if(!p){const n=pick(e.target);if(n!==ST.hover){ST.hover=n&&!n.root?n:null;stMark()}return}
   const dx=e.clientX-p.x,dy=e.clientY-p.y;if(Math.abs(dx)+Math.abs(dy)>5)p.moved=true;if(p.moved){ST.v.cx=p.cx-dx/ST.v.k;ST.v.cy=p.cy-dy/ST.v.k;stVB()}});
 b.addEventListener('pointerleave',()=>{if(!ST.ptr&&ST.hover){ST.hover=null;stMark()}});
 const end=e=>{
   const p=ST.ptr;ST.ptr=null;b.classList.remove('pan');
   if(!p||p.moved||e.type!=='pointerup')return;
   const now=Date.now(),n=p.n;
   if(n&&!n.root&&ST.ln===n&&now-ST.lt<400){ST.ln=null;stSetFocus(n);return}
   ST.ln=n;ST.lt=now;choose(n,e.ctrlKey||e.metaKey||e.shiftKey);
 };
 b.addEventListener('pointerup',end);b.addEventListener('pointercancel',end);
 b.addEventListener('keydown',e=>{if(e.key!=='Enter'&&e.key!==' ')return;const n=pick(e.target);if(n){e.preventDefault();choose(n,e.ctrlKey||e.metaKey||e.shiftKey)}});
 window.addEventListener('resize',()=>{if($('stdlg').open&&ST.root)stVB()});
}
