/* MolTable: Copy rows to and paste from a spreadsheet.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- copy rows to / paste from a spreadsheet ---------- */
const clipTyping=t=>!!(t&&t.closest&&t.closest('textarea,select,[contenteditable=""],[contenteditable="true"],input:not([type=checkbox]):not([type=radio]):not([type=button]):not([type=submit]):not([type=file])'));
function clipRows(){
  const s=view.filter(r=>sel.has(r.i));
  return s.length?s:(cur>=0&&rows[cur]?[rows[cur]]:[]);
}
function clipTsv(rs){
  const cs=colVis().slice(),cell=v=>String(v==null?'':v).replace(/[\t\r\n]+/g,' ');
  if(!cs.some(c=>c.t==='s'))cs.unshift({k:'_s',l:'SMILES',t:'s'});
  const val=(r,c)=>c.t==='s'?r.smi:c.t==='name'?r.name:c.t==='f'?r.formula:c.t==='n'?(r.v[c.k]==null?'':r.v[c.k].toFixed(c.d)):r.t[c.k];
  return[cs.map(c=>c.t==='s'?'SMILES':c.l),...rs.map(r=>cs.map(c=>val(r,c)))].map(a=>a.map(cell).join('\t')).join('\n');
}
function copyRowsCmd(){
  const rs=clipRows();if(!rs.length){hToast('Select compounds first, or click one to open its details');return}
  const t=clipTsv(rs),done=()=>hToast('Copied '+rs.length.toLocaleString()+' row'+(rs.length===1?'':'s')+' with a header line');
  if(navigator.clipboard&&navigator.clipboard.writeText)navigator.clipboard.writeText(t).then(done,()=>hToast('The browser blocked copying. Press '+MODK+'+C instead.'));
  else hToast('Press '+MODK+'+C to copy');
}
document.addEventListener('copy',e=>{
  if(!rows.length||document.querySelector('dialog[open]')||clipTyping(e.target))return;
  const g=window.getSelection();if(g&&String(g).length)return;
  const rs=clipRows();if(!rs.length)return;
  e.clipboardData.setData('text/plain',clipTsv(rs));e.preventDefault();
  hToast('Copied '+rs.length.toLocaleString()+' row'+(rs.length===1?'':'s')+' (paste into Excel)');
});
document.addEventListener('paste',async e=>{
  if(document.querySelector('dialog[open]')||clipTyping(e.target))return;
  const t=(e.clipboardData&&e.clipboardData.getData('text/plain'))||'';
  if(!t.trim())return;
  e.preventDefault();
  if(loadBusy||qBusy){hToast('Wait for the current task to finish first');return}
  if(!rows.length){
    let items=[];try{items=parseText(t)}catch(x){}
    if(!items.length){msg('The pasted text has no compounds. Include a SMILES column, or one SMILES per line.');return}
    await load(items);return;
  }
  await mergeFrom(new File([t],'pasted-from-clipboard.tsv',{type:'text/tab-separated-values'}));
});
