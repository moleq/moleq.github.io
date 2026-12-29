/* MolTable: Command palette, keyboard shortcuts, column controls and table navigation.
   Part of the application, loaded in numbered order from index.html. */

/* Command palette, keyboard shortcuts, column controls and table navigation */
(function(){
'use strict';
const SC=$('t').parentNode;
const isMac=/Mac|iPhone|iPad/i.test((navigator.platform||'')+' '+(navigator.userAgent||''));
const MOD=isMac?'⌘':'Ctrl';
const reduce=matchMedia('(prefers-reduced-motion: reduce)').matches;
let swallow=false,tf=0,tT=0,abortDrag=null;
const hold=()=>{swallow=true;setTimeout(()=>{swallow=false},0)};
function toast(m){const t=$('toast');t.textContent=m;t.hidden=false;clearTimeout(tT);tT=setTimeout(()=>{t.hidden=true},2400)}
$('kCmd').textContent=MOD+' K';

/* ----- where are we in the table ----- */
const per=()=>full?1:Math.max(1,Math.floor((SC.clientWidth-8)/TW));
const rh=()=>full?RH:TH;
const headH=()=>{const h=$('t').tHead;return full&&h?h.offsetHeight:0};
const first=()=>view.length?Math.min(view.length-1,Math.floor(SC.scrollTop/rh())*per()):0;
const shown=()=>Math.max(1,Math.floor((SC.clientHeight-headH())/rh()))*per();
function at(idx,mode){
  const h=rh(),top=Math.floor(idx/per())*h,hh=headH(),st=SC.scrollTop,ch=SC.clientHeight;
  let to=st;
  if(mode==='start')to=top;
  else if(top<st)to=top;
  else if(top+h+hh>st+ch)to=top+h+hh-ch;
  if(to!==st)SC.scrollTop=to;
}
let vp=null,vpv=null;
function posOf(i){
  if(vpv!==view||!vp||vp.size!==view.length){vp=new Map();for(let k=0;k<view.length;k++)vp.set(view[k].i,k);vpv=view}
  return vp.get(i);
}
function goTo(n){
  if(!view.length)return;
  n=Math.max(0,Math.min(view.length-1,n));
  showDetail(view[n].i);at(n,'nearest');
}
function step(d){
  if(!view.length)return;
  const p=cur>=0?posOf(cur):undefined;
  if(p===undefined)goTo(d>0?first():Math.min(view.length-1,first()+shown()-1));
  else goTo(p+d);
}
function selectAllVisible(){
  if(!view.length){toast('There are no compounds to select');return}
  for(const r of view)sel.add(r.i);
  rng='';body();count();plot();detailSel();
  toast('Selected '+view.length.toLocaleString()+' visible compound'+(view.length===1?'':'s'));
}

/* ----- toolbar: range readout, back to top, go to row ----- */
function tbUpd(){
  const has=rows.length>0;$('tbar').hidden=!has;
  if(!has){$('toTop').hidden=true;return}
  const n=view.length,a=first();
  $('trange').textContent=n?'Rows '+(a+1).toLocaleString()+' to '+Math.min(n,a+shown()).toLocaleString()+' of '+n.toLocaleString():'No rows';
  $('jump').placeholder=n?'1 to '+n.toLocaleString():'';
  $('toTop').hidden=SC.scrollTop<SC.clientHeight*.5;
  $('csum').textContent='Columns'+(full&&colHid.size?' ('+colHid.size+' hidden)':'');
}
window.tbUpd=tbUpd;
SC.addEventListener('scroll',()=>{if(!tf)tf=requestAnimationFrame(()=>{tf=0;tbUpd()})},{passive:true});
window.addEventListener('resize',()=>{if(full&&rows.length)colLayout();tbUpd()});
$('toTop').addEventListener('click',()=>{SC.scrollTo({top:0,behavior:reduce?'auto':'smooth'})});
function jump(){
  if(!view.length)return;
  const n=parseInt($('jump').value.replace(/[,\s]/g,''),10);
  if(!isFinite(n)||n<1){toast('Enter a row number from 1 to '+view.length.toLocaleString());$('jump').select();return}
  if(n>view.length)toast('There are only '+view.length.toLocaleString()+' rows, so this jumped to the last one');
  at(Math.min(n,view.length)-1,'start');tbUpd();
}
$('jGo').addEventListener('click',jump);
$('jump').addEventListener('keydown',e=>{if(e.key==='Enter'){e.preventDefault();jump()}});

/* ----- column menu ----- */
function panel(){
  const P=$('cpanel');
  if(!full){P.innerHTML='<p class="cph">Column controls apply to the full table. The gallery shows structures only.</p><div class="cpf"><button type="button" class="p" data-a="table">Show all columns</button></div>';return}
  colSync();
  const by=new Map(colAll().map(c=>[c.k,c]));
  P.innerHTML='<p class="cph">Pinned columns stay in view while you scroll sideways. You can also drag a header to reorder it, drag its right edge to resize it, or drop it on the bar that appears to hide it.</p>'
    +colOrder.map((k,i)=>{const c=by.get(k);return `<div class="cr" data-c="${esc(k)}"><label><input type="checkbox" data-a="vis" ${colHid.has(k)?'':'checked'}><span>${esc(c.l)}</span></label><label class="pn"><input type="checkbox" data-a="pin" ${colPin.has(k)?'checked':''}>Pin</label><button type="button" data-a="up" aria-label="Move ${esc(c.l)} up" ${i?'':'disabled'}>▲</button><button type="button" data-a="dn" aria-label="Move ${esc(c.l)} down" ${i<colOrder.length-1?'':'disabled'}>▼</button></div>`}).join('')
    +'<div class="cpf"><button type="button" data-a="all">Show all</button><button type="button" data-a="reset">Reset columns</button></div>';
}
function apply(f){
  table();panel();tbUpd();
  if(f){
    const p=f.split('|'),row=$('cpanel').querySelector('.cr[data-c="'+CSS.escape(p[0])+'"]');
    const el=row&&(row.querySelector('[data-a="'+p[1]+'"]:not(:disabled)')||row.querySelector('input'));
    if(el)el.focus();
  }
}
$('cpanel').addEventListener('click',e=>{
  const b=e.target.closest('button[data-a]');if(!b)return;
  const a=b.dataset.a,row=b.closest('.cr'),k=row&&row.dataset.c;
  if(a==='table'){$('bView').click();return}
  if(a==='up'||a==='dn'){
    const i=colOrder.indexOf(k),j=i+(a==='up'?-1:1);if(j<0||j>=colOrder.length)return;
    [colOrder[i],colOrder[j]]=[colOrder[j],colOrder[i]];apply(k+'|'+a);
  }else if(a==='all'){colHid.clear();apply()}
  else if(a==='reset'){colReset();apply()}
});
$('cpanel').addEventListener('change',e=>{
  const inp=e.target.closest('input[data-a]');if(!inp)return;
  const k=inp.closest('.cr').dataset.c;
  if(inp.dataset.a==='vis'){
    if(!inp.checked){
      if(colVis().length<=1){inp.checked=true;toast('At least one column must stay visible');return}
      colHid.add(k);
    }else colHid.delete(k);
  }else{inp.checked?colPin.add(k):colPin.delete(k)}
  apply(k+'|'+inp.dataset.a);
});
$('cmenu').addEventListener('toggle',()=>{if($('cmenu').open){['mmenu','amenu'].forEach(id=>{$(id).open=false});panel()}});
['mmenu','amenu'].forEach(id=>$(id).addEventListener('toggle',()=>{if($(id).open)$('cmenu').open=false}));
document.addEventListener('click',e=>{const m=$('cmenu');if(m.open&&!m.contains(e.target))m.open=false});
$('bView').addEventListener('click',()=>{setTimeout(()=>{tbUpd();if($('cmenu').open)panel()},0)});

/* ----- column header: pin, resize, drag to reorder or hide ----- */
SC.addEventListener('click',e=>{
  if(swallow){e.stopPropagation();e.preventDefault();return}
  const t=e.target.closest&&e.target.closest('.pinb,.rz');if(!t)return;
  e.stopPropagation();
  if(t.classList.contains('pinb')){
    const k=t.closest('th').dataset.c;
    colPin.has(k)?colPin.delete(k):colPin.add(k);
    table();if($('cmenu').open)panel();tbUpd();
  }
},true);
SC.addEventListener('dblclick',e=>{
  const rz=e.target.closest&&e.target.closest('.rz');
  if(rz){delete colW[rz.parentNode.dataset.c];colLayout()}
},true);
SC.addEventListener('pointerdown',e=>{
  if(e.button!==0||!full)return;
  const rz=e.target.closest('.rz');
  if(rz){startResize(e,rz);return}
  if(e.target.closest('.pinb'))return;
  const th=e.target.closest('thead th[data-c]');
  if(th&&e.pointerType!=='touch')startDrag(e,th);
});
function startResize(e,rz){
  const k=rz.parentNode.dataset.c,c=colVis().find(x=>x.k===k);if(!c)return;
  e.preventDefault();
  const x0=e.clientX,w0=colWid(c);
  try{rz.setPointerCapture(e.pointerId)}catch(_){}
  rz.classList.add('act');document.body.classList.add('rzing');
  const mv=ev=>{colW[k]=Math.max(48,Math.min(900,Math.round(w0+ev.clientX-x0)));colLayout()};
  const up=()=>{
    rz.removeEventListener('pointermove',mv);rz.removeEventListener('pointerup',up);rz.removeEventListener('pointercancel',up);
    rz.classList.remove('act');document.body.classList.remove('rzing');hold();tbUpd();
  };
  rz.addEventListener('pointermove',mv);rz.addEventListener('pointerup',up);rz.addEventListener('pointercancel',up);
}
function startDrag(e,th){
  const k=th.dataset.c,x0=e.clientX,y0=e.clientY,ghost=$('cghost'),dp=$('cdrop'),hz=$('hz');
  const label=(colAll().find(c=>c.k===k)||{}).l||k;
  let on=false,tgt=null,hide=false;
  const clean=()=>{
    window.removeEventListener('pointermove',mv);window.removeEventListener('pointerup',up);window.removeEventListener('pointercancel',cancel);
    document.body.classList.remove('colmv');ghost.hidden=true;dp.hidden=true;hz.hidden=true;hz.classList.remove('over');abortDrag=null;
  };
  const mv=ev=>{
    if(!on){
      if(Math.abs(ev.clientX-x0)+Math.abs(ev.clientY-y0)<8)return;
      on=true;document.body.classList.add('colmv');ghost.textContent=label;ghost.hidden=false;hz.hidden=false;abortDrag=cancel;
    }
    ghost.style.left=ev.clientX+12+'px';ghost.style.top=ev.clientY+12+'px';
    const over=document.elementFromPoint(ev.clientX,ev.clientY);
    hide=!!(over&&over.closest&&over.closest('#hz'));
    hz.classList.toggle('over',hide);
    tgt=null;dp.hidden=true;
    const r=SC.getBoundingClientRect();
    if(!hide&&ev.clientX>=r.left&&ev.clientX<=r.right&&ev.clientY>=r.top&&ev.clientY<=r.bottom){
      if(ev.clientX<r.left+40)SC.scrollLeft-=18;else if(ev.clientX>r.right-40)SC.scrollLeft+=18;
      for(const h of SC.querySelectorAll('thead th[data-c]')){
        const b=h.getBoundingClientRect();
        if(ev.clientX>=b.left&&ev.clientX<=b.right){
          const after=ev.clientX>b.left+b.width/2;tgt={k:h.dataset.c,after:after};
          dp.style.left=(after?b.right:b.left)-1+'px';dp.style.top=b.top+'px';dp.style.height=b.height+'px';dp.hidden=false;break;
        }
      }
    }
  };
  const cancel=()=>{const was=on;clean();if(was)hold()};
  const up=()=>{
    const was=on,h=hide,t=tgt;clean();
    if(!was)return;
    hold();
    if(h){
      if(colVis().length>1){colHid.add(k);apply()}else toast('At least one column must stay visible');
    }else if(t&&t.k!==k){
      colOrder=colOrder.filter(x=>x!==k);
      let i=colOrder.indexOf(t.k);if(t.after)i++;
      colOrder.splice(i,0,k);
      if(colPin.has(t.k))colPin.add(k);else colPin.delete(k);
      apply();
    }
  };
  window.addEventListener('pointermove',mv);window.addEventListener('pointerup',up);window.addEventListener('pointercancel',cancel);
}

/* ----- keyboard shortcuts ----- */
const typingEl=t=>!!(t&&t.closest&&t.closest('textarea,select,[contenteditable=""],[contenteditable="true"],input:not([type=checkbox]):not([type=radio]):not([type=button]):not([type=submit]):not([type=file])'));
const inTable=t=>t===document.body||t===document.documentElement||SC.contains(t)||$('detail').contains(t)||!!(t.closest&&t.closest('.twrap'));
function onEsc(e){
  if(abortDrag){abortDrag();return}
  if(document.querySelector('dialog[open]'))return;
  const t=e.target;
  if(typingEl(t)&&t.blur){t.blur();return}
  const m=[...document.querySelectorAll('details.mn[open]')];
  if(m.length){m.forEach(x=>{x.open=false});return}
  if(!$('detail').hidden){cur=-1;$('detail').hidden=true;markAct()}
}
function nav(e){
  const k=e.key,t=e.target;
  if(!['ArrowDown','ArrowUp','ArrowLeft','ArrowRight','PageDown','PageUp','Home','End',' '].includes(k))return;
  if(!rows.length||!inTable(t))return;
  if(k===' '){
    if(cur<0)return;
    if(t.closest&&t.closest('button,summary,a,[role=button]'))return;
    if(!(t===document.body||t===document.documentElement||SC.contains(t)))return;
  }
  e.preventDefault();
  const c=per();
  if(k==='ArrowDown')step(c);
  else if(k==='ArrowUp')step(-c);
  else if(k==='ArrowRight'){if(full)SC.scrollLeft+=90;else step(1)}
  else if(k==='ArrowLeft'){if(full)SC.scrollLeft-=90;else step(-1)}
  else if(k==='PageDown')step(shown());
  else if(k==='PageUp')step(-shown());
  else if(k==='Home')goTo(0);
  else if(k==='End')goTo(view.length-1);
  else if(k===' '){
    const el=document.querySelector('#t tr[data-i="'+cur+'"],#t .tile[data-i="'+cur+'"]');
    toggleSel(cur,el);
  }
}
document.addEventListener('keydown',e=>{
  if(e.isComposing)return;
  const k=e.key,mod=e.ctrlKey||e.metaKey,lk=k.length===1?k.toLowerCase():k;
  if(mod&&!e.shiftKey&&!e.altKey&&lk==='k'){e.preventDefault();togglePal();return}
  if(k==='Escape'){onEsc(e);return}
  if(e.altKey)return;
  const typing=typingEl(e.target),dlgOpen=!!document.querySelector('dialog[open]');
  if(mod&&!e.shiftKey&&lk==='a'){if(typing||dlgOpen)return;e.preventDefault();selectAllVisible();return}
  if(mod&&!typing&&!dlgOpen&&(lk==='z'||lk==='y')){e.preventDefault();hStep(lk==='y'||e.shiftKey?1:-1);return}
  if(mod||typing||dlgOpen)return;
  if(k==='/'){e.preventDefault();focusSearch();return}
  if(k==='?'){e.preventDefault();showHelp();return}
  nav(e);
});
function focusSearch(){openCard('Filters');const q=$('q');q.focus();q.select()}

/* ----- shortcut list ----- */
const SH=[
  [MOD+'+K','Open the command palette and type PCA, export, cluster, library and so on'],
  ['/','Focus the search box'],
  ['Esc','Close the open dialog, menu, palette or details panel'],
  [MOD+'+A','Select all visible compounds'],
  [MOD+'+Z','Undo the last data or structure edit'],
  [MOD+'+Shift+Z','Redo (also '+MOD+'+Y)'],
  ['↑ ↓','Previous or next compound, with its details'],
  ['← →','Gallery: previous or next compound. Table: scroll sideways'],
  ['PgUp PgDn','Move one screen'],
  ['Home End','First or last compound'],
  ['Space','Select or deselect the current compound'],
  [MOD+'+C','Copy the selected compounds (or the current one) as tab-separated text for Excel'],
  [MOD+'+V','Paste from Excel: loads an empty table, otherwise merges the pasted columns by name or structure'],
  ['?','Show this list']
];
function showHelp(){
  $('hlpl').innerHTML=SH.map(([a,b])=>'<dt>'+a.split(' ').map(g=>g.split('+').map(x=>'<kbd>'+esc(x)+'</kbd>').join('+')).join(' ')+'</dt><dd>'+esc(b)+'</dd>').join('');
  $('hlpm').textContent='Table columns: drag a header to reorder it, drag its right edge to resize it (double-click resets), drop it on the bar that appears to hide it, or click the pin mark to keep it in view.';
  if(!$('hlp').open)$('hlp').showModal();
}
$('bHelp').addEventListener('click',showHelp);
$('hlpX').addEventListener('click',()=>$('hlp').close());

/* ----- command palette ----- */
const dlg=$('cmdlg'),inp=$('cmq'),list=$('cml');
let items=[],actI=0,recent=[];
try{recent=JSON.parse(localStorage.getItem('molcmdrecent')||'[]')}catch(e){recent=[]}
function flash(el){el.scrollIntoView({block:'center',behavior:reduce?'auto':'smooth'});el.focus();el.classList.add('flash');setTimeout(()=>el.classList.remove('flash'),1500)}
function needTable(){if(!full)$('bView').click()}
function cmdList(){
  const L=[],add=(id,label,group,kw,run,key,dyn)=>L.push({id,label,group,kw:kw||'',run,key:key||'',dyn:!!dyn});
  const tab=t=>selectTab(t),clk=id=>()=>$(id).click(),an=id=>()=>{tab('analyze');$(id).click()},qa=id=>()=>{tab('quality');$(id).click()};
  add('scaf','Scaffolds','Analyze','bemis murcko rings frameworks',an('bScaf'));
  add('stree','Scaffold tree (circular)…','Analyze','scaffold hunter radial hierarchy circular tree rings dendrogram',an('bStree'));
  add('mpo','MPO score…','Analyze','mpo desirability score cns multi parameter optimisation weights',an('bMpo'));
  add('sar','SAR workflow…','Analyze','sar activity pic50 ligand efficiency lle cliff sali matrix potency',an('bSar'));
  add('pv','Pivot and group by…','Analyze','pivot group by aggregate mean median count summary cross tab compare',an('bPv'));
  add('rg','R-group decomposition…','Analyze','rgroup r group core substituent sar side chain',an('bRg'));
  add('clus','Clustering (Butina)…','Analyze','cluster group families similarity',()=>{tab('analyze');flash($('bClus'))});
  add('pick','Diversity pick (MaxMin)…','Analyze','diverse subset representative choose',()=>{tab('analyze');flash($('bPick'))});
  add('mat','Similarity matrix','Analyze','heatmap pairwise tanimoto',an('bMat'));
  add('pca','Chemical space (PCA)','Analyze','pca principal component map projection',an('bPca'));
  add('stat','Summary statistics','Analyze','stats mean median describe distribution',an('bStat'));
  add('dp','Drug-likeness and structural alerts…','Analyze','qed lipinski veber egan ghose muegge pains brenk rules alerts toxicophore reactive',qa('bDp'));
  add('std','Standardise structures','Data quality','salts neutralise clean charges stereochemistry',()=>{tab('quality');flash($('bStd'))});
  add('dup','Find duplicates','Data quality','copies repeated unique tautomer inchi',qa('bDup'));
  add('ik','Calculate InChIKeys','Data quality','inchi key identifier hash lookup rdkit',qa('bIk'));
  add('qual','Quality summary','Data quality','check problems',qa('bQual'));
  add('rep','Import report','Data quality','skipped failed unreadable errors',qa('bRep'));
  add('open','Open file…','File','load import csv sdf smiles tsv',()=>openPick('data'));
  add('proj','Open saved project…','File','load moltable project',()=>openPick('proj'));
  add('reset','Reset (clear table and start over)','File','clear empty new start over remove all',clk('bReset'));
  add('undo','Undo last change','Edit','revert back previous step',()=>hStep(-1),MOD+'+Z');
  add('redo','Redo','Edit','repeat again forward step',()=>hStep(1),MOD+'+Shift+Z');
  add('delsel','Delete selected compounds','Edit','remove rows erase',()=>$('bDelSel').click());
  add('privacy','Privacy and data','Help','upload local storage cookies offline delete saved remember',openPriv);
  add('paste','Paste SMILES…','File','type enter input',clk('bPaste'));
  add('save','Save project…','File','store keep download',clk('bSave'));
  add('lib','Library (compound database)','File','database search store millions',clk('bLib'));
  add('merge','Merge file…','File','join add columns',()=>$('mergeFile').click());
  add('sdf','Export SDF…','File','export download save structures',clk('bSdf'));
  add('csv','Export CSV','File','export download save table spreadsheet',clk('bExp'));
  add('xlsx','Export Excel (with structures)…','File','export download save xlsx spreadsheet images pictures',clk('bXlsx'));
  add('report','Report (print or PDF)','File','export pdf print',clk('bReport'));
  add('view',full?'Show structures only (gallery)':'Show all columns (table)','View','gallery tiles table columns toggle',clk('bView'));
  add('cols','Columns…','View','hide show reorder pin resize freeze',()=>{needTable();const m=$('cmenu');m.open=true;panel();const f=m.querySelector('input,button');if(f)f.focus()});
  add('colreset','Reset columns','View','default order width pin hidden',()=>{colReset();table();panel();tbUpd()});
  add('row','Go to row…','View','jump page number scroll',()=>{$('jump').focus();$('jump').select()});
  add('top','Back to top','View','scroll start first',()=>SC.scrollTo({top:0,behavior:reduce?'auto':'smooth'}));
  add('search','Search by name or SMILES','Search','find filter text',focusSearch,'/');
  add('selall','Select all visible compounds','Selection','everything all',selectAllVisible,MOD+'+A');
  add('desel','Clear selection','Selection','deselect none',clk('bDesel'));
  add('onlysel','Show selected only','Selection','only filter selected toggle',clk('onlySel'));
  add('clr','Clear filters','Search','reset remove filters',clk('bClr'));
  add('draw','Draw query…','Search','structure editor substructure sketch',clk('bDraw'));
  add('qclr','Clear query','Search','remove structure query',clk('bQclr'));
  const qm=(v,l,kw)=>add('qm'+v,l,'Search',kw,()=>{openCard('Filters');const m=$('qmode');m.value=v;m.dispatchEvent(new Event('change',{bubbles:true}));flash($('sub'))});
  qm('sub','Substructure search','query mode smarts contains');
  qm('sim','Similarity search','query mode tanimoto nearest');
  qm('scaf','Scaffold match','query mode ring framework');
  add('charts','More charts…','Plot','histogram graph chart',clk('bCharts'));
  add('chartexp','Export chart bins and data…','Plot','histogram bins export csv svg json python matplotlib replot external',clk('bCharts'));
  add('png','Save plot PNG','Plot','image export picture',clk('bPlotPng'));
  add('svg','Save plot SVG','Plot','vector image export figure publication illustrator inkscape',clk('bPlotSvg'));
  add('simrow','Find compounds similar to the current one','Search','similar analogs nearest neighbours details',()=>{if(cur>=0&&rows[cur])findSimilar(cur);else hToast('Click a compound first to open its details')});
  add('copyrows','Copy selected rows (for Excel)','Edit','clipboard tsv spreadsheet cells copy',()=>copyRowsCmd());
  add('tf','Filter tab','Sidebar','filters panel',()=>tab('filter'));
  add('ta','Analyze tab','Sidebar','analysis panel',()=>tab('analyze'));
  add('tq','Data quality tab','Sidebar','quality panel',()=>tab('quality'));
  add('tp','Plot tab','Sidebar','scatter plot panel',()=>tab('plot'));
  add('theme','Switch light or dark theme','View','appearance colour mode',clk('bTheme'));
  add('help','Keyboard shortcuts','Help','keys hotkeys',showHelp,'?');
  if(rows.length){
    const ks=[['name','Name',1],...num.map(c=>[c[0],c[1],0]),...txt.map(k=>[k,k,1])];
    for(const [k,l,tx] of ks){
      add('s+'+k,'Sort by '+l+(tx?' A to Z':' low to high'),'Sort','order ascending '+l,()=>{sk=k;sd=1;refresh()},'',1);
      add('s-'+k,'Sort by '+l+(tx?' Z to A':' high to low'),'Sort','order descending '+l,()=>{sk=k;sd=-1;refresh()},'',1);
    }
    add('s0','Remove sorting','Sort','order clear none',()=>{sk=null;refresh()},'',1);
    for(const c of num)add('f'+c[0],'Filter by '+c[1],'Filter','range minimum maximum '+c[1],()=>{
      openCard('Filters');$('fdet').open=true;ftab=isCalc(c[0])?'calc':'file';updTabs();
      const i=$('flt').querySelector('input[data-k="'+CSS.escape(c[0])+'"][data-b="min"]');if(i){i.scrollIntoView({block:'center'});i.focus()}
    },'',1);
    for(const c of colAll())add('c'+c.k,(colHid.has(c.k)?'Show':'Hide')+' column '+c.l,'Columns','visible table '+c.l,()=>{
      needTable();
      if(colHid.has(c.k))colHid.delete(c.k);
      else{if(colVis().length<=1){toast('At least one column must stay visible');return}colHid.add(c.k)}
      table();panel();tbUpd();
    },'',1);
  }
  return L;
}
function subseq(a,b){let j=0;for(let i=0;i<a.length&&j<b.length;i++)if(a[i]===b[j])j++;return j===b.length}
function score(c,toks){
  const L=c.label.toLowerCase(),K=(c.kw+' '+c.group).toLowerCase();let s=0;
  for(const t of toks){
    const i=L.indexOf(t);
    if(i===0)s+=0;else if(i>0&&/[\s(]/.test(L[i-1]))s+=1;else if(i>0)s+=2;
    else if(K.includes(t))s+=3;else if(t.length>2&&subseq(L,t))s+=5;else return -1;
  }
  return s;
}
function hl(label,toks){
  const low=label.toLowerCase(),m=new Array(label.length).fill(0);
  for(const t of toks){const i=low.indexOf(t);if(i>=0)for(let j=i;j<i+t.length;j++)m[j]=1}
  let h='',open=false;
  for(let j=0;j<label.length;j++){
    if(m[j]&&!open){h+='<mark>';open=true}
    if(!m[j]&&open){h+='</mark>';open=false}
    h+=esc(label[j]);
  }
  return h+(open?'</mark>':'');
}
function renderPal(){
  const toks=inp.value.trim().toLowerCase().split(/\s+/).filter(Boolean),all=cmdList();
  let out=[],head=null;
  if(!toks.length){
    const rc=recent.map(id=>all.find(c=>c.id===id)).filter(Boolean),stat=all.filter(c=>!c.dyn&&!rc.includes(c));
    out=rc.concat(stat);head={0:rc.length?'Recent':'All commands',[rc.length]:rc.length?'All commands':null};
  }else{
    out=all.map((c,n)=>({c,n,s:score(c,toks)})).filter(x=>x.s>=0).sort((a,b)=>a.s-b.s||a.n-b.n).map(x=>x.c).slice(0,60);
  }
  items=out;actI=0;
  let h='';
  out.forEach((c,n)=>{
    if(head&&head[n])h+='<li class="gh" role="presentation">'+head[n]+'</li>';
    h+='<li role="option" id="cm'+n+'" data-n="'+n+'" aria-selected="false"><span>'+hl(c.label,toks)+'</span><small>'+esc(c.key||c.group)+'</small></li>';
  });
  list.innerHTML=h||'<li class="gh" role="presentation">No command matches “'+esc(inp.value.trim())+'”</li>';
  $('cmn').textContent=toks.length?out.length+' match'+(out.length===1?'':'es'):'';
  setAct(0);
}
function setAct(n){
  if(!items.length){inp.removeAttribute('aria-activedescendant');return}
  actI=(n+items.length)%items.length;
  list.querySelectorAll('li[role=option]').forEach(li=>{const on=+li.dataset.n===actI;li.classList.toggle('on',on);li.setAttribute('aria-selected',on)});
  const el=$('cm'+actI);inp.setAttribute('aria-activedescendant','cm'+actI);if(el)el.scrollIntoView({block:'nearest'});
}
function runCmd(c){
  dlg.close();document.querySelectorAll('dialog[open]').forEach(d=>d.close());
  recent=[c.id,...recent.filter(x=>x!==c.id)].slice(0,5);
  try{localStorage.setItem('molcmdrecent',JSON.stringify(recent))}catch(e){}
  setTimeout(()=>{try{c.run()}catch(err){toast('That command could not run')}},30);
}
function openPal(){if(!dlg.open){inp.value='';dlg.showModal()}renderPal();inp.focus();inp.select()}
function togglePal(){dlg.open?dlg.close():openPal()}
inp.addEventListener('input',renderPal);
inp.addEventListener('keydown',e=>{
  if(e.key==='ArrowDown'){e.preventDefault();setAct(actI+1)}
  else if(e.key==='ArrowUp'){e.preventDefault();setAct(actI-1)}
  else if(e.key==='Enter'){e.preventDefault();if(items[actI])runCmd(items[actI])}
});
list.addEventListener('mousemove',e=>{const li=e.target.closest('li[role=option]');if(li&&+li.dataset.n!==actI)setAct(+li.dataset.n)});
list.addEventListener('click',e=>{const li=e.target.closest('li[role=option]');if(li&&items[+li.dataset.n])runCmd(items[+li.dataset.n])});
dlg.addEventListener('click',e=>{if(e.target===dlg)dlg.close()});
$('bCmd').addEventListener('click',openPal);
tbUpd();
})();
