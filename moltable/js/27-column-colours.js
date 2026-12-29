/* MolTable: Conditional column colouring.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- conditional column colouring ---------- */
(function(){
  let cc={},rcache=new Map(),rrows=null,rn=-1;
  window.ccGet=()=>JSON.parse(JSON.stringify(cc));
  window.ccSet=o=>{cc=o&&typeof o==='object'?JSON.parse(JSON.stringify(o)):{};rcache=new Map()};
  window.ccHas=k=>!!(cc[k]&&cc[k].t&&cc[k].t!=='none');
  const clamp=x=>Math.max(0,Math.min(1,x));
  function auto(k){
    if(rrows!==rows||rn!==num.length){rcache=new Map();rrows=rows;rn=num.length}
    let r=rcache.get(k);if(r)return r;
    const a=[];for(const q of rows){const v=q.v[k];if(v!=null&&isFinite(v))a.push(v)}
    a.sort((x,y)=>x-y);
    r=a.length?[a[Math.floor(.05*(a.length-1))],a[Math.ceil(.95*(a.length-1))]]:[0,1];
    if(r[0]===r[1])r=[a.length?a[0]-1:0,a.length?a[0]+1:1];
    rcache.set(k,r);return r;
  }
  const RC={green:[46,170,85],amber:[237,170,0],red:[224,72,72],blue:[60,140,230]};
  function hsl(h,s,l){h=((h%360)+360)%360/360;const f=(p,q,t)=>{if(t<0)t+=1;if(t>1)t-=1;return t<1/6?p+(q-p)*6*t:t<.5?q:t<2/3?p+(q-p)*(2/3-t)*6:p};
    const q=l<.5?l*(1+s):l+s-l*s,p=2*l-q;return[Math.round(255*f(p,q,h+1/3)),Math.round(255*f(p,q,h)),Math.round(255*f(p,q,h-1/3))]}
  function range(c,k){const a=auto(k),lo=c.lo!==''&&c.lo!=null&&isFinite(+c.lo)?+c.lo:a[0],hi=c.hi!==''&&c.hi!=null&&isFinite(+c.hi)?+c.hi:a[1];return[lo,hi===lo?lo+1:hi]}
  /* core: returns [r,g,b] or null. fb = fall back to a plain scale when the column has no rule */
  function core(k,v,fb){
    if(v==null||!isFinite(v))return null;
    const c=ccHas(k)?cc[k]:(fb?{t:'scale'}:null);if(!c)return null;
    if(c.t==='scale'||c.t==='hi'||c.t==='lo'){
      const[lo,hi]=range(c,k);let f=clamp((v-lo)/(hi-lo));
      if(c.t==='scale')return hsl(210-186*f,.75,.52);
      if(c.t==='lo')f=1-f;
      return hsl(130*f,.7,.45);
    }
    const a=+c.a,b=+c.b;if(!isFinite(a))return null;
    const ok=c.t==='ge'?v>=a:c.t==='le'?v<=a:c.t==='bt'?(isFinite(b)&&v>=Math.min(a,b)&&v<=Math.max(a,b)):false;
    return ok?(RC[c.col]||RC.green):null;
  }
  const AL=.42;
  window.ccBg=(k,v)=>{const g=core(k,v);return g?`background:rgba(${g[0]},${g[1]},${g[2]},${AL})`:''};
  window.ccCss=(k,v)=>{const g=core(k,v);return g?`rgb(${g[0]},${g[1]},${g[2]})`:''};
  window.ccRgb=(k,v)=>{const g=core(k,v);return g?'FF'+g.map(x=>Math.round(255-(255-x)*AL).toString(16).padStart(2,'0')).join('').toUpperCase():''};
  window.tileStyle=r=>{
    const k=cc.__tile;if(!k)return '';const g=core(k,r.v[k],true);
    return g?` style="box-shadow:inset 0 -5px 0 0 rgb(${g[0]},${g[1]},${g[2]})"`:'';
  };
  const T=[['none','No colouring'],['scale','Colour scale (low → high)'],['hi','Traffic light: high is good'],['lo','Traffic light: low is good'],['ge','Highlight if ≥ value'],['le','Highlight if ≤ value'],['bt','Highlight if between']];
  const redraw=()=>{rng='';body();try{plot()}catch(e){}};
  function sw(c){
    if(c.t==='scale')return 'linear-gradient(90deg,hsl(210,75%,52%),hsl(24,75%,52%))';
    if(c.t==='hi')return 'linear-gradient(90deg,hsl(0,70%,45%),hsl(130,70%,45%))';
    if(c.t==='lo')return 'linear-gradient(90deg,hsl(130,70%,45%),hsl(0,70%,45%))';
    if(c.t==='none')return 'transparent';
    const g=RC[c.col]||RC.green;return `rgba(${g[0]},${g[1]},${g[2]},.55)`;
  }
  function build(){
    const L=$('ccList');L.innerHTML='';
    $('ccTile').innerHTML='<option value="">None</option>'+num.map(([k,l])=>`<option value="${esc(k)}"${cc.__tile===k?' selected':''}>${esc(l)}</option>`).join('');
    for(const [k,l] of num){
      const c=cc[k]||{t:'none',col:'green'},d=document.createElement('div');d.className='ccr';d.dataset.k=k;
      const rule=['ge','le','bt'].includes(c.t),rng2=['scale','hi','lo'].includes(c.t);
      const au=rng2?auto(k):null,hid='style="visibility:hidden"';
      d.innerHTML=`<span class="nm" title="${esc(l)}">${esc(l)}</span>
        <select aria-label="Rule for ${esc(l)}">${T.map(([v,t])=>`<option value="${v}"${c.t===v?' selected':''}>${t}</option>`).join('')}</select>
        <input type="text" inputmode="decimal" data-f="${rule?'a':'lo'}" ${rule||rng2?'':hid} value="${esc(String((rule?c.a:c.lo)??''))}" placeholder="${rule?'value':au?au[0].toPrecision(3):'min'}" aria-label="${rule?'Value':'Minimum'}">
        <input type="text" inputmode="decimal" data-f="${c.t==='bt'?'b':'hi'}" ${c.t==='bt'||rng2?'':hid} value="${esc(String((c.t==='bt'?c.b:c.hi)??''))}" placeholder="${c.t==='bt'?'to':au?au[1].toPrecision(3):'max'}" aria-label="${c.t==='bt'?'Upper value':'Maximum'}">
        <select data-f="col" ${rule?'':hid} aria-label="Colour">${Object.keys(RC).map(x=>`<option${c.col===x?' selected':''}>${x}</option>`).join('')}</select>
        <span class="ccsw" style="background:${sw(c)}"></span>`;
      L.appendChild(d);
    }
    if(!num.length)L.innerHTML='<p class="hint">No numeric columns to colour yet.</p>';
  }
  $('ccTile').addEventListener('change',e=>{if(e.target.value)cc.__tile=e.target.value;else delete cc.__tile;redraw()});
  $('ccList').addEventListener('change',e=>{
    const row=e.target.closest('.ccr');if(!row)return;const k=row.dataset.k,c=cc[k]||(cc[k]={t:'none',col:'green'});
    if(e.target.tagName==='SELECT'&&!e.target.dataset.f){c.t=e.target.value;if(c.t==='none')delete cc[k];build()}
    else{const f=e.target.dataset.f;if(f)c[f]=e.target.value.trim()}
    redraw();
    if(cc[k]){const sw2=$('ccList').querySelector(`.ccr[data-k="${CSS.escape(k)}"] .ccsw`);if(sw2)sw2.style.background=sw(cc[k])}
  });
  $('bCC').onclick=()=>{build();$('ccdlg').showModal()};
  $('ccX').onclick=$('ccDone').onclick=()=>$('ccdlg').close();
  $('ccReset').onclick=()=>{cc={};build();redraw()};
})();
