/* MolTable: The privacy and saved-data dialog.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- privacy and saved data ---------- */
const remember=()=>{try{return localStorage.getItem('molremember')!=='off'}catch(e){return true}};
async function privStatus(){
  const el=$('pSt');$('pRem').checked=remember();
  if(!window.indexedDB){el.textContent='This browser does not allow saved tables.';return}
  el.textContent='Checking…';
  try{
    const sv=await IDB.get();
    el.textContent=sv&&sv.rows&&sv.rows.length?'A saved table is stored here: '+sv.rows.length.toLocaleString()+' compounds, saved '+new Date(sv.when).toLocaleString()+'.':(remember()?'No saved table. One is saved automatically after you load or change compounds.':'No saved table. Saving is switched off.');
  }catch(e){el.textContent='Could not check saved data in this browser.'}
}
async function wipeSession(){
  clearTimeout(asT);resumeSess=null;
  try{if(window.indexedDB)await IDB.del()}catch(e){}
  if(!rows.length)table();
}
function openPriv(){const m=$('mmenu');if(m)m.open=false;privStatus();if(!$('pdlg').open)$('pdlg').showModal()}
$('bPrivM').onclick=openPriv;
$('pdX').onclick=$('pdX2').onclick=()=>$('pdlg').close();
$('pRem').onchange=async e=>{
  try{localStorage.setItem('molremember',e.target.checked?'on':'off')}catch(x){}
  if(!e.target.checked)await wipeSession();else if(rows.length)autosave();
  privStatus();
};
$('pDel').onclick=async()=>{await wipeSession();await privStatus();hToast('Saved table deleted')};
function resumeBtn(){return resumeSess?'<button class="rs" onclick="resumeSession()" title="Saved '+esc(new Date(resumeSess.when).toLocaleString())+'">Resume last session ('+resumeSess.rows.length.toLocaleString()+' compounds)</button>':''}
async function offerResume(){
  resumeSess=null;
  if(!window.indexedDB||rows.length||!remember())return;
  try{
    const s=await IDB.get();if(!s||!s.rows||!s.rows.length||rows.length)return;
    resumeSess=s;table();
  }catch(e){}
}
function resumeSession(){
  const s=resumeSess;if(!s)return;
  const out=s.rows.map((a,i)=>({i,smi:a.s,name:a.n||'',formula:a.f||'',x:{},v:Object.assign({sim:null},a.v),t:a.t||{},fp:{}}));
  hMark();num=s.num.map(c=>c.slice());txt=s.txt.slice();if(!num.some(c=>c[0]==='sim'))num.splice(BASE.length,0,['sim','Sim',2]);
  lastReport=null;adopt(out,'Resumed your last session: '+out.length.toLocaleString()+' compounds with their properties and imported columns.');
}
offerResume();
$('bReset').onclick=async()=>{
  if(loadBusy){msg('Wait for the file to finish loading, or cancel it, before resetting.');return}
  if((rows.length||resumeSess)&&!confirm('Clear the table, filters and selection, and delete the saved last session?\n\nUndo can bring the table back until you reload the page. Filters, plots and column layout are not restored.'))return;
  clearTimeout(asT);
  hMark();num=BASE.map(b=>b.slice());num.splice(BASE.length,0,['sim','Sim',2]);txt=[];lastReport=null;
  cur=-1;if($('detail'))$('detail').hidden=true;
  adopt([],'Reset done. The table and your saved last session were cleared.');
  try{if(window.indexedDB)await IDB.del()}catch(e){}
  resumeSess=null;table();
};
