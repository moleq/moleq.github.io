/* MolTable: Collapsible cards and tabs in the sidebar.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- collapsible side cards ---------- */
const cards=[...document.querySelectorAll('aside .card')],used=new Map(),IDLE=120000;
function cardOf(name){return cards.find(c=>c.firstElementChild.textContent.trim()===name)}
function setCard(c,open){
  c.classList.toggle('shut',!open);c.firstElementChild.setAttribute('aria-expanded',open);
  if(open){used.set(c,Date.now());if(c===cardOf('Plot'))requestAnimationFrame(()=>{baseImg=null;plot()})}
}
function openCard(name){const c=cardOf(name);if(!c)return;if(c.dataset.tab&&c.dataset.tab!==curTab)selectTab(c.dataset.tab,false);if(c.classList.contains('shut'))setCard(c,true);else used.set(c,Date.now())}
cards.forEach((c,i)=>{
  const h=c.firstElementChild;h.tabIndex=0;h.setAttribute('role','button');
  setCard(c,i===0);
  h.addEventListener('click',()=>setCard(c,c.classList.contains('shut')));
  h.addEventListener('keydown',e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();h.click()}});
  for(const ev of['pointerdown','focusin','input'])c.addEventListener(ev,()=>used.set(c,Date.now()));
});
/* sidebar tabs: one group of cards at a time (cards no longer auto-collapse) */
let curTab='filter';
{const TABOF={'Filters':'filter','Scaffolds':'analyze','Analysis':'analyze','Data quality':'quality','Drug-likeness & alerts':'quality','Plot':'plot'};
 cards.forEach(c=>{c.dataset.tab=TABOF[c.firstElementChild.textContent.trim()]||'filter'})}
function selectTab(t,open){
  curTab=t;
  document.querySelectorAll('#stabs button').forEach(b=>b.setAttribute('aria-selected',b.dataset.t===t));
  cards.forEach(c=>c.classList.toggle('tabhide',c.dataset.tab!==t));
  if(open!==false)cards.forEach(c=>{if(c.dataset.tab===t)setCard(c,true)});
}
document.querySelectorAll('#stabs button').forEach(b=>b.addEventListener('click',()=>selectTab(b.dataset.t)));
selectTab('filter');
{const A={scaf:['bScaf',1],stree:['bStree',1],clus:['bClus',0],pick:['bPick',0],mat:['bMat',1],pca:['bPca',1],stat:['bStat',1]};
 document.querySelectorAll('#amenu [data-a]').forEach(b=>b.addEventListener('click',()=>{
  const [id,run]=A[b.dataset.a],t=$(id);selectTab('analyze');
  if(run)t.click();
  else{t.scrollIntoView({block:'center',behavior:'smooth'});t.focus();t.classList.add('flash');setTimeout(()=>t.classList.remove('flash'),1500)}
 }))}
