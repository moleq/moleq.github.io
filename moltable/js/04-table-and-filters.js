/* MolTable: Search and property filters, the refresh cycle, the table and gallery, column layout and the compound detail panel.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- UI ---------- */
const CALC=new Set([...BASE.map(b=>b[0]),...DPK,'sim','cluster','pc1','pc2','copies']),isCalc=k=>CALC.has(k);
let ftab='calc';
function grp(fn){
  const c=num.filter(x=>isCalc(x[0])),f=num.filter(x=>!isCalc(x[0]));
  return '<optgroup label="Calculated by MolTable">'+c.map(fn).join('')+'</optgroup>'+(f.length?'<optgroup label="From file">'+f.map(fn).join('')+'</optgroup>':'');
}
function updTabs(){
  const cnt=g=>Object.keys(fl).filter(k=>isCalc(k)===g).length;
  document.querySelectorAll('.ftabs button').forEach(b=>{
    const calc=b.dataset.t==='calc',n=cnt(calc),on=b.dataset.t===ftab;
    b.textContent=(calc?'Calculated by MolTable':'From file')+(n?' ('+n+')':'');
    b.classList.toggle('on',on);b.setAttribute('aria-selected',on);
  });
  if($('fcalc')){$('fcalc').hidden=ftab!=='calc';$('ffile').hidden=ftab!=='file'}
}
function buildUI(){
  const frow=([k,l])=>{
    let a=1e99,b=-1e99;for(const r of rows){const v=r.v[k];if(v!=null){a=Math.min(a,v);b=Math.max(b,v)}}
    const p=x=>isFinite(x)?(+x.toFixed(2)):'';
    return `<div class="fr"><span>${esc(l)}</span><input type="text" inputmode="decimal" data-k="${esc(k)}" data-b="min" placeholder="${p(a)}" aria-label="${esc(l)} minimum"><input type="text" inputmode="decimal" data-k="${esc(k)}" data-b="max" placeholder="${p(b)}" aria-label="${esc(l)} maximum"></div>`;
  };
  const cl=num.filter(x=>isCalc(x[0])),fi=num.filter(x=>!isCalc(x[0]));
  if(ftab==='file'&&!fi.length)ftab='calc';
  $('flt').innerHTML=`<div class="ftabs" role="tablist"><button type="button" role="tab" data-t="calc"></button><button type="button" role="tab" data-t="file" ${fi.length?'':'disabled title="The loaded file has no numeric columns"'}></button></div><div id="fcalc">${cl.map(frow).join('')}</div><div id="ffile">${fi.map(frow).join('')}</div>`;
  updTabs();
  const opts=grp(([k,l])=>`<option value="${esc(k)}">${esc(l)}</option>`);
  $('px').innerHTML=opts;$('py').innerHTML=opts;$('px').value='mw';$('py').value='logp';
  $('pcol').innerHTML='<option value="">Colour: none</option>'+grp(([k,l])=>`<option value="${esc(k)}">Colour: ${esc(l)}</option>`);
  $('sortSel').innerHTML='<option value="">No sorting</option><option value="name|1">Name A–Z</option>'+grp(([k,l])=>`<option value="${esc(k)}|1">${esc(l)} ↑</option><option value="${esc(k)}|-1">${esc(l)} ↓</option>`);
}
$('flt').addEventListener('click',e=>{const b=e.target.closest('.ftabs button');if(!b||b.disabled)return;ftab=b.dataset.t;updTabs()});
$('flt').addEventListener('input',e=>{
  const k=e.target.dataset.k;if(!k)return;
  const g=b=>{const v=$('flt').querySelector(`[data-k="${CSS.escape(k)}"][data-b="${b}"]`).value.trim();return v===''||isNaN(+v)?null:+v};
  const mn=g('min'),mx=g('max');
  if(mn==null&&mx==null)delete fl[k];else fl[k]={min:mn,max:mx};
  refresh();
});
let tmr;
$('q').addEventListener('input',()=>{clearTimeout(tmr);tmr=setTimeout(refresh,150)});
$('sub').addEventListener('input',()=>{updatePreview();clearTimeout(tmr);tmr=setTimeout(refresh,400)});
$('onlySel').addEventListener('change',refresh);
$('pcol').addEventListener('change',()=>{baseImg=null;plot()});
$('px').addEventListener('change',plot);$('py').addEventListener('change',plot);
$('bClr').onclick=()=>{fl={};$('q').value='';$('sub').value='';updatePreview();$('onlySel').checked=false;$('flt').querySelectorAll('input').forEach(i=>i.value='');refresh()};
$('bDesel').onclick=()=>{sel=new Set();$('onlySel').checked=false;refresh()};

function refresh(){
  if(!rows.length){draw();return}
  const tq=$('q').value.trim().toLowerCase(),ss=$('sub').value.trim(),mode=$('qmode').value,thr=+$('thr').value;
  if(mode==='sim')simRun(ss);else if(simKey){simTok++;simBusy=false;for(const r of rows)r.v.sim=null;simKey=''}
  let qs=null;
  if(mode==='scaf'&&ss){if(!scafDone)buildScaf();else{try{qs=scafSmi(ss)}catch(e){}if(!qs)msg('The query has no ring scaffold.')}}
  if(mode==='sub'&&ss!==subKey){subKey=ss;subHit=null;subTok++;if(ss)subRun(ss)}
  let mx=0;if(mode==='sim'&&ss)for(const r of rows)if(r.v.sim!=null&&r.v.sim>mx)mx=r.v.sim;
  const cut=thr*mx-1e-9;
  view=rows.filter(r=>{
    if(tq&&!(r.name.toLowerCase().includes(tq)||r.smi.toLowerCase().includes(tq)||(r.t&&r.t.InChIKey&&r.t.InChIKey.toLowerCase().includes(tq))))return false;
    for(const k in fl){const v=r.v[k],f=fl[k];if(f.min!=null&&(v==null||v<f.min))return false;if(f.max!=null&&(v==null||v>f.max))return false}
    if(mode==='sub'&&subHit&&!subHit.has(r.i))return false;
    if(mode==='sim'&&ss&&!simBusy&&(r.v.sim==null||r.v.sim<cut))return false;
    if(mode==='scaf'&&ss&&scafDone&&(!qs||r.scaf!==qs))return false;
    if(scafSel&&r.scaf!==scafSel)return false;
    if(clusSel&&r.v.cluster!==clusSel)return false;
    if(alertSel&&(r.t.Alerts||'').split('; ').indexOf(alertSel)<0)return false;
    if($('onlySel').checked&&!sel.has(r.i))return false;
    return true;
  });
  if(sk){const n=num.some(c=>c[0]===sk);view.sort((a,b)=>{
    let x=n?a.v[sk]:(sk==='name'?a.name:sk==='formula'?a.formula:a.t[sk]),y=n?b.v[sk]:(sk==='name'?b.name:sk==='formula'?b.formula:b.t[sk]);
    if(x==null)return 1;if(y==null)return -1;
    return(n?x-y:String(x).localeCompare(String(y)))*sd});}
  page=0;$('t').parentNode.scrollTop=0;draw();
}
function draw(){table();plot();count();markScaf();markClus();markAlert();syncSort();fcount()}
function fcount(){const n=Object.keys(fl).length;$('fsum').textContent='Property filters'+(n?' ('+n+' active)':'');updTabs()}
function syncSort(){const e=$('sortSel'),v=sk?sk+'|'+sd:'';e.value=[...e.options].some(o=>o.value===v)?v:''}
$('sortSel').addEventListener('change',e=>{const v=e.target.value;if(!v)sk=null;else{const a=v.split('|');sk=a[0];sd=+a[1]}refresh()});
function count(){
  $('count').innerHTML=rows.length?`<span>${view.length} of ${rows.length} compounds</span><span>${sel.size} selected</span>`:'';
  if(window.tbUpd)tbUpd();
}

let RH=90,rng='',rf=0,full=false,cur=-1;

/* ---------- column layout: order, width, visibility and pinning ---------- */
let colOrder=[],colHid=new Set(),colW={},colPin=new Set();
const colDefPins=()=>new Set(innerWidth>=760?['_s','name']:[]);
colPin=colDefPins();
function colReset(){if(window.ccSet)ccSet({});colOrder=[];colHid=new Set();colW={};colPin=colDefPins()}
function colSnap(){return{o:colOrder.slice(),h:[...colHid],w:Object.assign({},colW),p:[...colPin],cc:window.ccGet?ccGet():{}}}
function colRestore(c){
  if(!c||typeof c!=='object')return;
  if(window.ccSet)ccSet(c.cc);
  colOrder=Array.isArray(c.o)?c.o.slice():[];colHid=new Set(c.h||[]);colW=Object.assign({},c.w||{});
  colPin=new Set(Array.isArray(c.p)?c.p:[...colDefPins()]);
}
function colAll(){
  const a=[{k:'_s',l:'Structure',t:'s'},{k:'name',l:'Name',t:'name'},{k:'formula',l:'Formula',t:'f'}];
  for(const c of num)a.push({k:c[0],l:c[1],t:'n',d:c[2]});
  for(const k of txt)a.push({k:k,l:k,t:'t'});
  return a;
}
function colSync(){
  const all=colAll(),ks=all.map(c=>c.k),ko=new Set(ks);
  colOrder=colOrder.filter(k=>ko.has(k));
  const have=new Set(colOrder);
  ks.forEach((k,i)=>{
    if(have.has(k))return;
    let at=0;
    for(let j=i-1;j>=0;j--){const p=colOrder.indexOf(ks[j]);if(p>=0){at=p+1;break}}
    colOrder.splice(at,0,k);have.add(k);
  });
  return all;
}
function colVis(){
  const all=colSync(),by=new Map(all.map(c=>[c.k,c]));
  let v=colOrder.filter(k=>!colHid.has(k)).map(k=>by.get(k));
  if(!v.length&&all.length){colHid.delete(all[0].k);v=[all[0]]}
  const pn=v.filter(c=>colPin.has(c.k)),un=v.filter(c=>!colPin.has(c.k));
  pn.forEach((c,i)=>{c.p=i;c.pl=i===pn.length-1});
  un.forEach(c=>{c.p=-1;c.pl=false});
  return pn.concat(un);
}
let colFit=1;
function colDef(c){return c.t==='s'?132:c.t==='name'?200:c.t==='f'?110:c.t==='n'?Math.max(76,Math.min(180,34+c.l.length*9)):140}
const colFlex=c=>!colW[c.k]&&!colPin.has(c.k)&&c.t!=='s';
function colWid(c){return colW[c.k]||(colFlex(c)?Math.max(56,Math.round(colDef(c)*colFit)):colDef(c))}
function colLayout(){
  const t=$('t');
  if(!full){t.style.cssText='';return}
  const cs=colVis();let sum=0,left=0,fixed=0,flex=0;const vars=[];
  colFit=1;
  for(const c of cs){if(colFlex(c))flex+=colDef(c);else fixed+=colWid(c)}
  const avail=t.parentNode.clientWidth-2-fixed;
  if(flex>avail&&avail>0)colFit=Math.max(.7,avail/flex);
  t.querySelectorAll('col').forEach((el,j)=>{if(cs[j])el.style.width=colWid(cs[j])+'px'});
  for(const c of cs){const w=colWid(c);sum+=w;if(c.p>=0){vars.push('--pl'+c.p+':'+left+'px');left+=w}}
  t.style.cssText='width:'+sum+'px;'+vars.join(';');
}
function thOf(c){
  const srt=c.t!=='s',pn=c.p>=0,pinned=colPin.has(c.k);
  const cls=[c.t==='n'?'n':'',srt?'':'ns',pn?'pin':'',c.pl?'pl':''].filter(Boolean).join(' ');
  return `<th class="${cls}" data-c="${esc(c.k)}"${srt?` data-k="${esc(c.k)}"`:''}${pn?` style="left:var(--pl${c.p})"`:''}>${esc(c.l)}${sk===c.k?(sd>0?' ▲':' ▼'):''}<span class="pinb${pinned?' on':''}" role="button" title="${pinned?'Unpin column':'Pin column to the left'}">⊣</span><i class="rz" title="Drag to resize, double-click to reset"></i></th>`;
}
function cellOf(r,c){
  const pn=c.p>=0,cl=pn?(c.pl?' pin pl':' pin'):'',st=pn?` style="left:var(--pl${c.p})"`:'';
  switch(c.t){
    case 's':return `<td class="th${cl}" draggable="true" title="Drag into the query box, or double-click to use as query"${st}>${thumb(r)}</td>`;
    case 'name':return `<td class="nm${cl}"${st}>${esc(r.name||'–')}<small title="${esc(r.smi)}">${esc(r.smi)}</small></td>`;
    case 'f':return `<td class="${cl.trim()}"${st}>${esc(r.formula)}</td>`;
    case 'n':{const v=r.v[c.k],bg=v==null||!window.ccBg?'':ccBg(c.k,v),st2=bg?(st?st.replace(/"$/,';'+bg+'"'):` style="${bg}"`):st;return `<td class="n${cl}"${st2}>${v==null?'':v.toFixed(c.d)}</td>`}
    default:return `<td class="${cl.trim()}"${st}>${esc(r.t[c.k])}</td>`;
  }
}
const svgc=new Map();
function thumb(r){let s=svgc.get(r.i);if(s===undefined){try{s=OCL.Molecule.fromSmiles(r.smi).toSVG(120,84)}catch(e){s=''}if(svgc.size>1500)svgc.clear();svgc.set(r.i,s)}return s}
function table(){
  const t=$('t');
  if(!rows.length){t.innerHTML='';$('pg').innerHTML='';
    t.outerHTML='<table id="t"></table>';
    $('t').innerHTML='<tbody><tr><td class="empty" style="white-space:normal"><p>No compounds loaded yet.</p><div class="row"><button class="p" onclick="openPick(\'data\')">Open file</button><button onclick="openPick(\'proj\')">Open saved project</button><button onclick="$(\'bPaste\').click()">Paste SMILES</button>'+resumeBtn()+'</div><p>Open SMILES lists, CSV/TSV files with a SMILES column, SDF files, or a saved MolTable project. You can also drop a file anywhere on this page.</p></td></tr></tbody>';return}
  const cs=colVis();
  t.className=full?'cust':'';
  t.innerHTML=(full?'<colgroup>'+cs.map(()=>'<col>').join('')+'</colgroup>':'')+'<thead><tr>'+cs.map(thOf).join('')+'</tr></thead><tbody></tbody>';
  if(!full&&t.tHead)t.tHead.remove();$('pg').innerHTML='';rng='';colLayout();body();
}
function body(){
  const w=$('t').parentNode,tb=$('t').tBodies[0];if(!tb)return;
  if(!full)return bodyTiles(w,tb);
  const top=w.scrollTop,vh=w.clientHeight||600;
  const a=Math.max(0,Math.floor(top/RH)-6),b=Math.min(view.length,Math.ceil((top+vh)/RH)+6),key=a+':'+b+':'+view.length;
  if(key===rng)return;rng=key;
  const cols=colVis(),cs=cols.length;
  if(!view.length){tb.innerHTML=`<tr><td class="empty" colspan="${cs}">No compounds match the current filters.</td></tr>`;return}
  let h=`<tr><td class="sp" colspan="${cs}" style="height:${a*RH}px"></td></tr>`;
  for(let k=a;k<b;k++){
    const r=view[k];
    h+=`<tr data-i="${r.i}" class="${sel.has(r.i)?'sel':''}${r.i===cur?' act':''}">`+cols.map(c=>cellOf(r,c)).join('')+'</tr>';
  }
  h+=`<tr><td class="sp" colspan="${cs}" style="height:${(view.length-b)*RH}px"></td></tr>`;
  tb.innerHTML=h;
  const r0=tb.querySelector('tr[data-i]');
  if(r0&&Math.abs(r0.offsetHeight-RH)>1){RH=r0.offsetHeight;rng='';body()}
}
const TW=150,TH=118;
function bodyTiles(w,tb){
  const cols=Math.max(1,Math.floor((w.clientWidth-8)/TW)),nr=Math.ceil(view.length/cols),top=w.scrollTop,vh=w.clientHeight||600;
  const a=Math.max(0,Math.floor(top/TH)-2),b=Math.min(nr,Math.ceil((top+vh)/TH)+2),key='t'+a+':'+b+':'+view.length+':'+cols;
  if(key===rng)return;rng=key;
  if(!view.length){tb.innerHTML='<tr><td class="empty">No compounds match the current filters.</td></tr>';return}
  let h=`<tr><td class="gal"><div style="height:${a*TH}px"></div><div class="tiles" style="width:${cols*TW}px">`;
  for(let k=a*cols,e=Math.min(view.length,b*cols);k<e;k++){
    const r=view[k],on=sel.has(r.i);
    h+=`<div class="tile${on?' sel':''}${r.i===cur?' act':''}" data-i="${r.i}" draggable="true"${window.tileStyle?tileStyle(r):''} title="${esc(r.name||r.smi)}"><input type="checkbox" class="tk" ${on?'checked':''} aria-label="Select compound">${thumb(r)}</div>`;
  }
  tb.innerHTML=h+`</div><div style="height:${(nr-b)*TH}px"></div></td></tr>`;
}
$('bView').onclick=()=>{full=!full;$('bView').textContent=full?'Structures only':'Show all columns';$('t').parentNode.scrollTop=0;table()};
window.addEventListener('resize',()=>{rng='';body()});
$('t').parentNode.addEventListener('scroll',()=>{if(!rf)rf=requestAnimationFrame(()=>{rf=0;body()})});
function toggleSel(i,el){
  sel.has(i)?sel.delete(i):sel.add(i);
  if(el){el.classList.toggle('sel',sel.has(i));const c=el.querySelector('.tk');if(c)c.checked=sel.has(i)}
  count();plot();if(cur===i)detailSel();
}
function cropSvg(s,pad=8,maxW=300,maxH=210,maxScale=1.6){
  if(!s)return s;
  const h=document.createElement('div');h.style.cssText='position:absolute;left:-9999px;top:0;visibility:hidden';h.innerHTML=s;
  const sv=h.querySelector('svg');if(!sv)return s;document.body.appendChild(h);
  try{
    const b=sv.getBBox();if(!(b.width>0&&b.height>0))return s;
    const x=b.x-pad,y=b.y-pad,w=b.width+2*pad,hh=b.height+2*pad,k=Math.min(maxW/w,maxH/hh,maxScale);
    sv.setAttribute('viewBox',x+' '+y+' '+w+' '+hh);sv.setAttribute('width',Math.round(w*k));sv.setAttribute('height',Math.round(hh*k));
    return sv.outerHTML;
  }catch(e){return s}finally{h.remove()}
}
function showDetail(i){
  cur=i;const r=rows[i],d=$('detail');let svg='';
  try{svg=cropSvg(OCL.Molecule.fromSmiles(r.smi).toSVG(260,180))}catch(e){}
  const props=num.filter(c=>r.v[c[0]]!=null).map(([k,l,dg])=>`<dt>${esc(l)}</dt><dd>${r.v[k].toFixed(dg)}</dd>`).join('');
  const ex=txt.filter(k=>r.t[k]).map(k=>`<dt>${esc(k)}</dt><dd>${esc(r.t[k])}</dd>`).join('');
  d.innerHTML=`<div class="dh"><b>${esc(r.name||'Compound '+(i+1))}</b><button id="dClose" aria-label="Close details">×</button></div><div class="dsvg">${svg}</div><dl><dt>SMILES</dt><dd class="sm">${esc(r.smi)}</dd><dt>Formula</dt><dd>${esc(r.formula)}</dd>${props}${ex}</dl><div class="row" style="margin:0"><button id="dSel"></button><button id="dQ">Use as query</button><button id="dSim" title="Search by similarity to this compound, best matches first">Find similar</button><button id="dCp">Copy SMILES</button><button id="dImg">Copy image</button><button id="dMol">Copy Molfile</button><button id="dName">Edit name</button><button id="dEdit">Edit structure</button><button id="dDel" title="Remove this compound. You can undo this.">Delete</button></div>`;
  d.hidden=false;detailSel();markAct();
}
function findSimilar(i){
  const r=rows[i];if(!r)return;
  if(qBusy||loadBusy){hToast('Wait for the current task to finish first');return}
  openCard('Filters');
  $('qmode').value='sim';$('sub').value=r.smi;updatePreview();
  sk='sim';sd=-1;
  $('qmode').dispatchEvent(new Event('change',{bubbles:true}));
  hToast('Showing compounds similar to '+(r.name||'compound '+(i+1))+', best matches first');
}
function detailSel(){const b=$('dSel');if(b&&cur>=0)b.textContent=sel.has(cur)?'Deselect':'Select'}
function markAct(){document.querySelectorAll('.tile,#t tbody tr[data-i]').forEach(t=>t.classList.toggle('act',+t.dataset.i===cur))}
$('detail').addEventListener('click',e=>{
  const id=e.target.id;
  if(id==='dClose'){cur=-1;$('detail').hidden=true;markAct()}
  else if(id==='dSel')toggleSel(cur,document.querySelector(`.tile[data-i="${cur}"]`));
  else if(id==='dQ')setQuery(rows[cur].smi);
  else if(id==='dSim')findSimilar(cur);
  else if(id==='dName')editName();
  else if(id==='dEdit')editStructure();
  else if(id==='dDel'){const r=rows[cur];if(r&&!qBusy&&!loadBusy){removeRows(new Set([r]),'deleting '+(r.name||'compound '+(r.i+1)));msg('Deleted 1 compound. '+rows.length.toLocaleString()+' remain. Press '+MODK+'+Z or Undo to bring it back.')}}
  else if(id==='dCp'){if(navigator.clipboard)navigator.clipboard.writeText(rows[cur].smi).catch(()=>{});e.target.textContent='Copied';setTimeout(()=>{e.target.textContent='Copy SMILES'},1200)}
});
$('t').parentNode.addEventListener('click',e=>{
  const h=e.target.closest('th[data-k]');
  if(h){const k=h.dataset.k;if(sk===k)sd=-sd;else{sk=k;sd=1}refresh();return}
  const tile=e.target.closest('.tile');
  if(tile){const i=+tile.dataset.i;if(e.target.classList.contains('tk'))toggleSel(i,tile);else showDetail(i);return}
  const tr=e.target.closest('tbody tr[data-i]');
  if(tr)toggleSel(+tr.dataset.i,tr);
});
