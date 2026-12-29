/* MolTable: Pivot and group-by.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- pivot and group by ---------- */
let pvOut=null;
const pvKeys=()=>[['','(none)'],['__sel','Selected / not selected'],['__cl','Cluster'],['__sc','Scaffold'],...txt.map(k=>[k,k]),...num.map(c=>['#'+c[0],c[1]+' (5 bins)'])];
let pvBins={};
function pvKey(r,k){
  if(k[0]==='#'){const c=k.slice(1),x=r.v[c];if(x==null||!isFinite(x))return '(no value)';
    if(!pvBins[k]){const a=view.map(q=>q.v[c]).filter(v=>v!=null&&isFinite(v)),lo=Math.min(...a),hi=Math.max(...a),dg=(num.find(q=>q[0]===c)||[0,0,2])[2];pvBins[k]={lo,w:(hi-lo)/5||1,dg:Math.max(dg,1)}}
    const b=pvBins[k],i=Math.min(4,Math.floor((x-b.lo)/b.w));return (b.lo+i*b.w).toFixed(b.dg)+' to '+(b.lo+(i+1)*b.w).toFixed(b.dg)}
  if(k==='__sel')return sel.has(r.i)?'Selected':'Not selected';
  if(k==='__cl')return r.v.cluster==null?'(not clustered)':'Cluster '+r.v.cluster;
  if(k==='__sc')return r.scaf?r.scaf:'(no scaffold)';
  return r.t[k]||'(blank)';
}
function pvStat(a,f){
  if(f==='count')return a.length;if(!a.length)return null;
  if(f==='sum')return a.reduce((x,y)=>x+y,0);if(f==='min')return Math.min(...a);if(f==='max')return Math.max(...a);
  const mu=a.reduce((x,y)=>x+y,0)/a.length;if(f==='mean')return mu;
  if(f==='sd')return a.length>1?Math.sqrt(a.reduce((x,y)=>x+(y-mu)**2,0)/(a.length-1)):null;
  const s=a.slice().sort((x,y)=>x-y),h=s.length>>1;return s.length%2?s[h]:(s[h-1]+s[h])/2;
}
function pvRun(){
  const R=$('pvR').value,C=$('pvC').value,V=$('pvV').value,A=$('pvA').value,rs=view;pvBins={};
  if(R==='__sc')rs.forEach(r=>{if(r.scaf==null){try{r.scaf=scafSmi(r.smi)}catch(e){r.scaf=''}}});
  const dg=(num.find(c=>c[0]===V)||[0,0,2])[2],rk=new Map(),ck=new Set();
  for(const r of rs){
    const a=pvKey(r,R),c=C?pvKey(r,C):'';ck.add(c);
    let g=rk.get(a);if(!g){g={rows:[],cells:new Map()};rk.set(a,g)}g.rows.push(r);
    let x=g.cells.get(c);if(!x){x=[];g.cells.set(c,x)}x.push(r);
  }
  const cols=[...ck].sort((a,b)=>a.localeCompare(b,undefined,{numeric:true}));
  const val=a=>{const v=a.map(r=>r.v[V]).filter(x=>x!=null&&isFinite(x));return pvStat(v,A)};
  const fmt=v=>v==null?'':A==='count'?String(v):v.toFixed(Math.max(dg,2));
  const groups=[...rk].map(([k,g])=>({k,g,t:val(g.rows)})).sort((a,b)=>b.g.rows.length-a.g.rows.length);
  if(R[0]==='#')groups.sort((a,b)=>a.g.rows[0].v[R.slice(1)]-b.g.rows[0].v[R.slice(1)]);
  pvOut={groups,cols,C,fmt,val,R,V,A};
  $('pvInfo').textContent=rs.length.toLocaleString()+' compounds in '+groups.length.toLocaleString()+' group'+(groups.length===1?'':'s')+'. Click a group to select its compounds.';
  const lab=(k)=>R==='__sc'&&k[0]!=='('?(()=>{try{return cropSvg(OCL.Molecule.fromSmiles(k).toSVG(110,76),4,110,76,1.4)}catch(e){return esc(k)}})():esc(k);
  $('pvTab').innerHTML='<table style="border-collapse:collapse;width:100%"><thead><tr><th style="text-align:left">Group</th><th>Compounds</th>'+(C?cols.map(c=>`<th>${esc(c)}</th>`).join(''):'')+`<th>${A==='count'?'Count':esc(($('pvV').selectedOptions[0]||{}).text||'')+' · '+A}</th></tr></thead><tbody>`+
    groups.slice(0,500).map((o,i)=>`<tr data-g="${i}" style="border-top:1px solid var(--ln);cursor:pointer"><td>${lab(o.k)}</td><td style="text-align:right">${o.g.rows.length}</td>`+(C?cols.map(c=>`<td style="text-align:right">${fmt(val(o.g.cells.get(c)||[]))}</td>`).join(''):'')+`<td style="text-align:right"><b>${fmt(o.t)}</b></td></tr>`).join('')+'</tbody></table>'+(groups.length>500?'<p style="font-size:12px">Showing the 500 largest groups. Export CSV for all.</p>':'');
  $('pvCsv').disabled=!groups.length;
}
function pvOpen(){
  if(!rows.length){msg('Load compounds first.');return}
  const keep=[$('pvR').value,$('pvC').value,$('pvV').value],opt=(a)=>a.map(([k,l])=>`<option value="${esc(k)}">${esc(l)}</option>`).join('');
  $('pvR').innerHTML=opt(pvKeys().slice(1));$('pvC').innerHTML=opt(pvKeys());
  $('pvV').innerHTML=opt([['','(count compounds)'],...num.map(c=>[c[0],c[1]])]);
  if(keep[0])$('pvR').value=keep[0];if(keep[1])$('pvC').value=keep[1];if(keep[2])$('pvV').value=keep[2];
  $('pvdlg').showModal();pvRun();
}
['pvR','pvC','pvV','pvA'].forEach(id=>$(id).addEventListener('change',pvRun));
$('bPv').onclick=pvOpen;$('pvX').onclick=()=>$('pvdlg').close();
$('pvTab').addEventListener('click',e=>{
  const tr=e.target.closest('tr[data-g]');if(!tr||!pvOut)return;
  for(const r of pvOut.groups[+tr.dataset.g].g.rows)sel.add(r.i);
  $('onlySel').checked=true;refresh();$('pvdlg').close();
});
$('pvCsv').onclick=()=>{
  const q=v=>'"'+String(v==null?'':v).replace(/"/g,'""')+'"',o=pvOut,L=[['Group','Compounds',...(o.C?o.cols:[]),o.A==='count'?'Count':o.V+' '+o.A].map(q).join(',')];
  for(const x of o.groups)L.push([x.k,x.g.rows.length,...(o.C?o.cols.map(c=>o.fmt(o.val(x.g.cells.get(c)||[]))):[]),o.fmt(x.t)].map(q).join(','));
  const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([L.join('\n')],{type:'text/csv'}));a.download='pivot.csv';a.click();
};
