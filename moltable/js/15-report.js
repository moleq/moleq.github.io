/* MolTable: Printable HTML and PDF report.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- report (HTML / PDF) ---------- */
const REPCSS='body{font:12px/1.4 system-ui,sans-serif;color:#111;margin:24px}h1{font-size:20px;margin:0}h2{font-size:14px;margin:18px 0 4px}header p{color:#555;margin:4px 0 10px}table{border-collapse:collapse;width:100%;margin:6px 0}th,td{border-bottom:1px solid #ccc;padding:4px 6px;text-align:left;vertical-align:middle}th{background:#f2f2f2}td.n,th.n{text-align:right;font-variant-numeric:tabular-nums}tr{break-inside:avoid}svg{display:block;width:150px;height:105px}.smi{font:10px ui-monospace,monospace;word-break:break-all;max-width:220px}.np{padding:6px 12px}@media print{.np{display:none}body{margin:0}}@page{size:A4 landscape;margin:12mm}';
$('bReport').onclick=()=>{
  if(!rows.length){msg('Nothing to report yet.');return}
  $('rnSel').textContent=sel.size.toLocaleString();$('rnView').textContent=view.length.toLocaleString();
  document.querySelectorAll('input[name=rs]').forEach(r=>{r.disabled=r.value==='sel'&&!sel.size;r.checked=r.value===(sel.size?'sel':'view')});
  $('rdlg').showModal();
};
$('rX').onclick=()=>$('rdlg').close();
let repBusy=false;
async function buildReport(){
  const which=document.querySelector('input[name=rs]:checked').value;
  const src=which==='sel'?rows.filter(r=>sel.has(r.i)):view.slice();
  if(!src.length){msg('There are no compounds to report.');return null}
  const CAP=1000,use=src.slice(0,CAP),title=($('rTitle').value||'MolTable report').trim(),wf=$('rFile').checked;
  const cols=num.filter(c=>use.some(r=>r.v[c[0]]!=null)&&(wf||isCalc(c[0]))),tc=wf?txt:[];
  const f=(v,d)=>v==null?'':(+v).toFixed(d);
  let h='<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>'+esc(title)+'</title><style>'+REPCSS+'</style></head><body>';
  h+='<header><h1>'+esc(title)+'</h1><p>'+new Date().toLocaleDateString()+' · '+use.length.toLocaleString()+' compounds'+(src.length>CAP?' (first '+CAP.toLocaleString()+' of '+src.length.toLocaleString()+')':'')+' · created with MolTable</p><button class="np" onclick="window.print()">Print / save as PDF</button></header>';
  if($('rStat').checked&&cols.length){
    h+='<h2>Summary statistics</h2><table><tr><th>Property</th><th class="n">N</th><th class="n">Min</th><th class="n">Mean</th><th class="n">Max</th></tr>';
    for(const [k,l,dg] of cols){const v=use.map(r=>r.v[k]).filter(x=>x!=null);if(!v.length)continue;h+='<tr><td>'+esc(l)+'</td><td class="n">'+v.length+'</td><td class="n">'+f(Math.min(...v),dg)+'</td><td class="n">'+f(v.reduce((a,b)=>a+b,0)/v.length,dg)+'</td><td class="n">'+f(Math.max(...v),dg)+'</td></tr>'}
    h+='</table>';
  }
  h+='<h2>Compounds</h2><table><tr><th>#</th><th>Structure</th><th>Name</th>'+($('rSmi').checked?'<th>SMILES</th>':'')+cols.map(c=>'<th class="n">'+esc(c[1])+'</th>').join('')+tc.map(k=>'<th>'+esc(k)+'</th>').join('')+'</tr>';
  let t0=performance.now();
  for(let i=0;i<use.length;i++){
    const r=use[i];
    h+='<tr><td>'+(i+1)+'</td><td>'+thumb(r)+'</td><td>'+esc(r.name||'')+'</td>'+($('rSmi').checked?'<td class="smi">'+esc(r.smi)+'</td>':'')+cols.map(([k,l,dg])=>'<td class="n">'+f(r.v[k],dg)+'</td>').join('')+tc.map(k=>'<td>'+esc(r.t[k]||'')+'</td>').join('')+'</tr>';
    if(performance.now()-t0>40){msg('Building report · '+(i+1).toLocaleString()+' of '+use.length.toLocaleString());await yieldUI();t0=performance.now()}
  }
  msg('');return h+'</table></body></html>';
}
$('rHtml').onclick=async()=>{
  $('rdlg').close();if(repBusy)return;repBusy=true;
  try{const h=await buildReport();if(h){dl(new Blob([h],{type:'text/html'}),'moltable-report.html');msg('Report saved as moltable-report.html. Open it and use its Print button to make a PDF.')}}
  catch(e){msg('Report failed: '+(e&&e.message||e))}finally{repBusy=false}
};
$('rPdf').onclick=async()=>{
  $('rdlg').close();if(repBusy)return;repBusy=true;
  try{
    const h=await buildReport();if(!h)return;
    const fr=document.createElement('iframe');fr.style.cssText='position:fixed;right:0;bottom:0;width:0;height:0;border:0';fr.srcdoc=h;
    fr.onload=()=>{try{fr.contentWindow.focus();fr.contentWindow.print()}catch(e){msg('Printing is blocked in this window. Use Download HTML and press Print in the saved report.')}setTimeout(()=>fr.remove(),120000)};
    document.body.appendChild(fr);
  }catch(e){msg('Report failed: '+(e&&e.message||e))}finally{repBusy=false}
};
