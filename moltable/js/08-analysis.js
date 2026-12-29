/* MolTable: Butina clustering, MaxMin diversity pick, similarity matrix, PCA and summary statistics.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- analysis: clustering, diversity, matrix, PCA, statistics ---------- */
const MAXA=5000,MAXP=20000;
const aName=()=>$('aFp').selectedOptions[0].text;
function addCols(defs){
  let ch=false;for(const d of defs)if(!num.some(c=>c[0]===d[0])){num.push(d);ch=true}
  if(!ch)return;
  const px=$('px').value,py=$('py').value,pc=$('pcol').value;
  buildUI();
  $('flt').querySelectorAll('input[data-k]').forEach(i=>{const f=fl[i.dataset.k];if(f&&f[i.dataset.b]!=null)i.value=f[i.dataset.b]});
  $('px').value=px;$('py').value=py;$('pcol').value=pc;
}
async function prepFps(set,meth,label){
  const F=new Array(set.length);let t0=performance.now();const st=t0;
  for(let i=0;i<set.length;i++){
    F[i]=fpOf(set[i],meth);
    if(performance.now()-t0>40){msg(label+': calculating '+(FPL[meth]||meth)+' fingerprints · '+i.toLocaleString()+' of '+set.length.toLocaleString()+etaTxt(st,i,set.length));await tick();t0=performance.now()}
  }
  return F;
}
function guard(max){
  if(!rows.length){msg('Load compounds first.');return null}
  if(aBusy){msg('An analysis is already running.');return null}
  if(clusSel){clusSel=0;refresh()}
  const set=view.slice();
  if(set.length<2){msg('Need at least 2 compounds in the table.');return null}
  if(set.length>max){msg('This analysis is limited to '+max.toLocaleString()+' compounds. '+set.length.toLocaleString()+' are shown, so filter the table first.');return null}
  return set;
}
async function runCluster(){
  const set=guard(MAXA);if(!set)return;
  const n=set.length,meth=$('aFp').value,t=Math.min(1,Math.max(0,+$('cT').value||0.6));
  aBusy=true;
  try{
    const F=await prepFps(set,meth,'Clustering');
    const nb=Array.from({length:n},()=>[]);let t0=performance.now();
    for(let i=0;i<n;i++){
      for(let j=i+1;j<n;j++)if(tani(F[i],F[j])>=t){nb[i].push(j);nb[j].push(i)}
      if(performance.now()-t0>40){msg('Clustering… '+i+' of '+n);await tick();t0=performance.now()}
    }
    const order=[...Array(n).keys()].sort((a,b)=>nb[b].length-nb[a].length||a-b),done=new Int32Array(n),cl=[];
    for(const i of order){
      if(done[i])continue;
      const m=[i];done[i]=cl.length+1;
      for(const j of nb[i])if(!done[j]){done[j]=cl.length+1;m.push(j)}
      cl.push({cen:i,m});
    }
    cl.sort((a,b)=>b.m.length-a.m.length);
    for(const r of rows)r.v.cluster=null;
    cl.forEach((c,k)=>{for(const i of c.m)set[i].v.cluster=k+1});
    clusInfo={list:cl.map((c,k)=>({id:k+1,cen:set[c.cen],size:c.m.length})),n,t,name:aName()};
    addCols([['cluster','Cluster',0]]);
    sk='cluster';sd=1;$('pcol').value='cluster';openCard('Plot');
    listClus();refresh();
    const sg=cl.filter(c=>c.m.length===1).length;
    msg(`${cl.length} clusters from ${n} compounds (${aName()}, Tanimoto ≥ ${t.toFixed(2)}); ${sg} singletons. Largest cluster: ${cl[0].m.length}.`);
  }catch(e){msg('Clustering failed: '+(e&&e.message||e))}
  aBusy=false;
}
function listClus(){
  if(!clusInfo){$('clusout').innerHTML='';$('bCen').hidden=true;return}
  const top=clusInfo.list.slice(0,12);
  $('clusout').innerHTML=top.map(c=>{let v='';try{v=OCL.Molecule.fromSmiles(c.cen.smi).toSVG(110,76)}catch(e){}return `<button class="cc" data-c="${c.id}" title="Cluster ${c.id}: ${c.size} compound${c.size>1?'s':''}, centroid ${esc(c.cen.name||c.cen.smi)}">${v}<b>${c.size}</b></button>`}).join('')
    +`<p class="hint" style="grid-column:1/-1">${clusInfo.list.length} clusters (largest 12 shown). Click one to filter the table.</p>`;
  $('bCen').hidden=false;markClus();
}
function markClus(){
  $('bClusClr').hidden=!clusSel;
  document.querySelectorAll('.cc').forEach(b=>b.classList.toggle('on',+b.dataset.c===clusSel));
}
$('clusout').addEventListener('click',e=>{const b=e.target.closest('.cc');if(!b)return;const c=+b.dataset.c;clusSel=clusSel===c?0:c;refresh()});
$('bClusClr').onclick=()=>{clusSel=0;refresh()};
$('bCen').onclick=()=>{
  if(!clusInfo)return;
  sel=new Set(clusInfo.list.map(c=>c.cen.i));clusSel=0;$('onlySel').checked=true;refresh();
  msg(sel.size+' cluster centroids selected, one per cluster. Untick "Selected only" to see everything again.');
};
$('bClus').onclick=runCluster;

async function runPick(){
  const set=guard(MAXA);if(!set)return;
  const n=set.length,k=Math.floor(+$('dN').value);
  if(!(k>=1)){msg('Enter how many compounds to pick.');return}
  if(k>=n){msg('Pick fewer compounds than the '+n+' shown in the table.');return}
  aBusy=true;
  try{
    const F=await prepFps(set,$('aFp').value,'Diversity pick');
    const md=new Float64Array(n).fill(Infinity),pk=[];let t0=performance.now();
    let s=0,lo=2;for(let j=1;j<n;j++){const v=tani(F[0],F[j]);if(v<lo){lo=v;s=j}}
    while(pk.length<k){
      pk.push(s);md[s]=-1;
      let nx=-1,best=-1;
      for(let j=0;j<n;j++){
        if(md[j]<0)continue;
        const d=1-tani(F[s],F[j]);if(d<md[j])md[j]=d;
        if(md[j]>best){best=md[j];nx=j}
      }
      if(nx<0)break;s=nx;
      if(performance.now()-t0>40){msg('Diversity pick: '+pk.length+' of '+k);await tick();t0=performance.now()}
    }
    let sum=0,c=0;for(let a=0;a<pk.length;a++)for(let b=a+1;b<pk.length;b++){sum+=tani(F[pk[a]],F[pk[b]]);c++}
    sel=new Set(pk.map(i=>set[i].i));$('onlySel').checked=true;refresh();
    msg(`${pk.length} diverse compounds selected from ${n} (MaxMin, ${aName()}). Mean pairwise Tanimoto of the picks: ${c?(sum/c).toFixed(2):'n/a'}. Untick "Selected only" to see everything again.`);
  }catch(e){msg('Diversity pick failed: '+(e&&e.message||e))}
  aBusy=false;
}
$('bPick').onclick=runPick;

/* similarity matrix */
async function openMatrix(){
  if(!rows.length){msg('Load compounds first.');return}
  const set=rows.filter(r=>sel.has(r.i));
  if(set.length<2||set.length>40){msg('Select 2 to 40 compounds first (currently '+set.length+'). Click rows or drag on the plot.');return}
  const meth=$('aFp').value,n=set.length;
  const F=await prepFps(set,meth,'Matrix');msg('');
  const M=Array.from({length:n},(_,i)=>Float64Array.from({length:n},(_,j)=>i===j?1:0));
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){M[i][j]=M[j][i]=tani(F[i],F[j])}
  const ord=[0],left=new Set([...Array(n).keys()].slice(1));
  while(left.size){const l=ord[ord.length-1];let b=-1,bv=-1;for(const j of left)if(M[l][j]>bv){bv=M[l][j];b=j}ord.push(b);left.delete(b)}
  mat={set:ord.map(i=>set[i]),M:ord.map(a=>ord.map(b=>M[a][b])),n,name:aName()};
  $('mtitle').textContent='Similarity matrix: '+n+' compounds ('+mat.name+', Tanimoto)';
  $('mleg').innerHTML=mat.set.map(r=>`<li>${esc(r.name||r.smi)}</li>`).join('');
  $('minfo').textContent='Hover a cell to compare two compounds. Compounds are ordered so similar ones sit together.';
  $('mdlg').showModal();drawMat();
}
const MM=30;
function drawMat(){
  if(!mat)return;
  const cv2=$('mcv'),W=Math.max(300,Math.min(700,cv2.parentNode.clientWidth||700)),d=window.devicePixelRatio||1,n=mat.n,cell=(W-MM)/n,H=W;
  cv2.width=W*d;cv2.height=H*d;cv2.style.aspectRatio=W+'/'+H;
  const c=cv2.getContext('2d');c.setTransform(d,0,0,d,0,0);c.clearRect(0,0,W,H);
  const ac=css('--ac'),el=css('--el'),mut=css('--mut');
  c.fillStyle=el;c.fillRect(MM,MM,cell*n,cell*n);c.fillStyle=ac;
  for(let i=0;i<n;i++)for(let j=0;j<n;j++){c.globalAlpha=Math.max(.02,mat.M[i][j]);c.fillRect(MM+j*cell,MM+i*cell,cell+.5,cell+.5)}
  c.globalAlpha=1;c.fillStyle=mut;c.font='11px system-ui,sans-serif';c.textAlign='center';c.textBaseline='middle';
  const st=n>25?2:1;
  for(let i=0;i<n;i+=st){c.fillText(i+1,MM+(i+.5)*cell,MM/2);c.fillText(i+1,MM/2,MM+(i+.5)*cell)}
}
$('mcv').addEventListener('mousemove',e=>{
  if(!mat)return;const r=$('mcv').getBoundingClientRect(),sc=r.width/(+$('mcv').style.aspectRatio.split('/')[0]||r.width);
  const x=(e.clientX-r.left)/sc,y=(e.clientY-r.top)/sc,cell=(r.width/sc-MM)/mat.n,j=Math.floor((x-MM)/cell),i=Math.floor((y-MM)/cell);
  if(i<0||j<0||i>=mat.n||j>=mat.n)return;
  const a=mat.set[i],b=mat.set[j],sv=r=>{try{return OCL.Molecule.fromSmiles(r.smi).toSVG(120,84)}catch(_){return ''}};
  $('minfo').innerHTML=`${sv(a)}<div><b style="color:var(--ink);font-size:16px">${mat.M[i][j].toFixed(2)}</b><br>${i+1}. ${esc(a.name||'')}<br>${j+1}. ${esc(b.name||'')}</div>${sv(b)}`;
});
$('mCsv').onclick=()=>{
  if(!mat)return;const q=s=>'"'+String(s).replace(/"/g,'""')+'"';
  const hd=['',...mat.set.map(r=>r.name||r.smi)].map(q).join(',');
  const ls=[hd].concat(mat.M.map((row,i)=>[q(mat.set[i].name||mat.set[i].smi),...row.map(v=>v.toFixed(3))].join(',')));
  const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([ls.join('\n')],{type:'text/csv'}));a.download='moltable-similarity-matrix.csv';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000);
};
$('mX').onclick=()=>$('mdlg').close();
$('bMat').onclick=openMatrix;
window.addEventListener('resize',()=>{if($('mdlg').open)drawMat()});

/* chemical space: PCA of fingerprint bits (sparse power iteration) */
async function runPCA(){
  if(!rows.length){msg('Load compounds first.');return}
  if(aBusy){msg('An analysis is already running.');return}
  const set=rows.length<=MAXP?rows:view.slice();
  if(set.length<3){msg('Need at least 3 compounds.');return}
  if(set.length>MAXP){msg('PCA is limited to '+MAXP.toLocaleString()+' compounds. Filter the table first.');return}
  aBusy=true;
  try{
    const meth=$('aFp').value,F=await prepFps(set,meth,'PCA'),n=set.length;
    let D=0;for(const f of F)if(f.length&&f[f.length-1]+1>D)D=f[f.length-1]+1;
    const mu=new Float64Array(D);for(const f of F)for(const b of f)mu[b]++;
    let tv=0;for(let b=0;b<D;b++){mu[b]/=n;tv+=mu[b]*(1-mu[b])}
    if(!(tv>0)){msg('All fingerprints are identical, so there is nothing to project.');aBusy=false;return}
    const proj=v=>{let m=0;for(let b=0;b<D;b++)m+=mu[b]*v[b];const u=new Float64Array(n);for(let i=0;i<n;i++){let a=-m;for(const b of F[i])a+=v[b];u[i]=a}return u};
    const back=u=>{let su=0;for(let i=0;i<n;i++)su+=u[i];const w=new Float64Array(D);for(let i=0;i<n;i++)for(const b of F[i])w[b]+=u[i];for(let b=0;b<D;b++)w[b]-=mu[b]*su;return w};
    const norm=v=>{let s=0;for(const x of v)s+=x*x;s=Math.sqrt(s)||1;for(let i=0;i<v.length;i++)v[i]/=s;return s};
    const pcs=[],ev=[];let t0=performance.now();
    for(let k=0;k<2;k++){
      let v=Float64Array.from({length:D},(_,b)=>Math.sin(b*(k+1.7)+1));norm(v);
      for(let it=0;it<60;it++){
        let w=back(proj(v));
        for(const p of pcs){let d=0;for(let b=0;b<D;b++)d+=w[b]*p[b];for(let b=0;b<D;b++)w[b]-=d*p[b]}
        norm(w);v=w;
        if(performance.now()-t0>40){msg('PCA: component '+(k+1)+', iteration '+it);await tick();t0=performance.now()}
      }
      const u=proj(v);let s=0;for(const x of u)s+=x*x;ev.push(s/n/tv);pcs.push(v);
    }
    for(const r of rows){r.v.pc1=null;r.v.pc2=null}
    const u1=proj(pcs[0]),u2=proj(pcs[1]);
    set.forEach((r,i)=>{r.v.pc1=u1[i];r.v.pc2=u2[i]});
    addCols([['pc1','PC1',2],['pc2','PC2',2]]);
    $('px').value='pc1';$('py').value='pc2';baseImg=null;refresh();
    msg(`Chemical space map built from ${n} compounds (${aName()}). PC1 explains ${(ev[0]*100).toFixed(1)}% of the variance, PC2 ${(ev[1]*100).toFixed(1)}%. The plot now shows PC1 against PC2; try "Colour: Cluster".`);
  }catch(e){msg('PCA failed: '+(e&&e.message||e))}
  aBusy=false;
}
$('bPca').onclick=()=>{openCard('Plot');runPCA()};

/* summary statistics */
function spark(vs,a,b){
  const N=16,h=new Array(N).fill(0),sp=b>a?b-a:1;
  for(const v of vs)h[Math.min(N-1,Math.floor((v-a)/sp*N))]++;
  const mx=Math.max(...h)||1;
  return `<svg viewBox="0 0 ${N*5} 22" preserveAspectRatio="none" aria-hidden="true">`+h.map((c,i)=>`<rect x="${i*5}" y="${22-c/mx*22}" width="4" height="${c/mx*22}" style="fill:var(--ac)"/>`).join('')+'</svg>';
}
function openStats(){
  if(!rows.length){msg('Load compounds first.');return}
  const src=sel.size?rows.filter(r=>sel.has(r.i)):view,skip=new Set(['sim','cluster','pc1','pc2']);
  if(!src.length){msg('No compounds to summarise.');return}
  const q=(a,p)=>{const x=(a.length-1)*p,l=Math.floor(x),u=Math.ceil(x);return a[l]+(a[u]-a[l])*(x-l)};
  let h='<thead><tr><th>Property</th><th>n</th><th>Min</th><th>Median</th><th>Mean</th><th>SD</th><th>Max</th><th>Distribution</th></tr></thead><tbody>';
  for(const[k,l,dg]of num){
    if(skip.has(k))continue;
    const vs=src.map(r=>r.v[k]).filter(v=>v!=null).sort((x,y)=>x-y);if(!vs.length)continue;
    const mean=vs.reduce((x,y)=>x+y,0)/vs.length,sd=vs.length>1?Math.sqrt(vs.reduce((x,y)=>x+(y-mean)**2,0)/(vs.length-1)):0,f=x=>x.toFixed(Math.max(dg,1));
    h+=`<tr><td>${esc(l)}</td><td>${vs.length}</td><td>${f(vs[0])}</td><td>${f(q(vs,.5))}</td><td>${f(mean)}</td><td>${f(sd)}</td><td>${f(vs[vs.length-1])}</td><td>${spark(vs,vs[0],vs[vs.length-1])}</td></tr>`;
  }
  $('stab').innerHTML=h+'</tbody>';
  $('stitle').textContent='Summary statistics: '+src.length+(sel.size?' selected':' shown')+' compounds';
  $('sdlg').showModal();
}
$('sX').onclick=()=>$('sdlg').close();
$('bStat').onclick=openStats;
