/* MolTable: Histogram and other charts, chart data export and PNG export of plots.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- charts ---------- */
let vtab='hist',vgeo=null,vlast=null,vrec=null;
const PAL=i=>`hsl(${(i*137.5+200)%360},62%,56%)`;
function mm(a){let lo=Infinity,hi=-Infinity;for(const x of a){if(x<lo)lo=x;if(x>hi)hi=x}return[lo,hi]}
function qtl(a,p){const x=(a.length-1)*p,l=Math.floor(x),u=Math.ceil(x);return a[l]+(a[u]-a[l])*(x-l)}
function vSet(){return $('vScope').value==='sel'?rows.filter(r=>sel.has(r.i)):view}
function vInit(h){
  const c=$('vcv'),W=Math.max(320,Math.min(860,$('vdlg').clientWidth-40)),d=window.devicePixelRatio||1;
  if(vrec){const x=svgCtx(W,h);vrec.x=x;x.fillStyle=css('--sf');x.fillRect(0,0,W,h);return{x,W,H:h}}
  c.width=W*d;c.height=h*d;c.style.aspectRatio=W+'/'+h;
  const x=c.getContext('2d');x.setTransform(d,0,0,d,0,0);x.fillStyle=css('--sf');x.fillRect(0,0,W,h);
  return{x,W,H:h};
}
function vEmpty(t){vlast=null;const{x,W}=vInit(150);x.fillStyle=css('--mut');x.font='13px system-ui,sans-serif';x.textAlign='center';x.fillText(t,W/2,75);vgeo=null;$('vinfo').textContent=''}
function vGroups(set){
  const g=$('vGroup').value;if(!g)return[{name:'All',rows:set}];
  const key=g==='cluster'?r=>r.v.cluster==null?'(none)':'Cluster '+r.v.cluster:r=>r.t[g]||'(blank)';
  const m=new Map();for(const r of set){const k=key(r);if(!m.has(k))m.set(k,[]);m.get(k).push(r)}
  let arr=[...m].map(([name,rs])=>({name,rows:rs}));
  if(g==='cluster')arr.sort((a,b)=>(parseInt(a.name.slice(8))||1e9)-(parseInt(b.name.slice(8))||1e9));else arr.sort((a,b)=>b.rows.length-a.rows.length);
  if(arr.length>10){const rest=arr.slice(9).flatMap(x=>x.rows);arr=arr.slice(0,9);arr.push({name:'Other',rows:rest})}
  return arr;
}
function colorFn(ck){
  if(!ck)return null;const mut=css('--mut');
  if(ck==='cluster')return r=>r.v.cluster==null?mut:`hsl(${(r.v.cluster*137.5)%360},65%,58%)`;
  let a=1e99,b=-1e99;for(const r of rows){const v=r.v[ck];if(v!=null){if(v<a)a=v;if(v>b)b=v}}
  const sp=b>a?b-a:1;return r=>r.v[ck]==null?mut:`hsl(${220-190*((r.v[ck]-a)/sp)},75%,55%)`;
}
function legend(x,W,T,grs){
  x.font='11px system-ui,sans-serif';x.textAlign='left';x.textBaseline='middle';
  let yy=T+4;grs.forEach((g,gi)=>{x.fillStyle=PAL(gi);x.fillRect(W-130,yy-5,10,10);x.fillStyle=css('--ink');x.fillText((g.name.length>14?g.name.slice(0,13)+'…':g.name)+' ('+g.rows.length+')',W-116,yy);yy+=15});
}
function drawHist(){
  const k=$('vProp').value,set=vSet().filter(r=>r.v[k]!=null);
  if(!set.length)return vEmpty('No compounds with a value for this property in the chosen set.');
  let[a,b]=mm(set.map(r=>r.v[k]));if(a===b){a-=.5;b+=.5}
  const nb=Math.max(2,Math.min(200,Math.floor(+$('vBins').value)||20)),bw=(b-a)/nb,bi=v=>Math.min(nb-1,Math.floor((v-a)/bw));
  const grs=vGroups(set),cnt=grs.map(()=>new Array(nb).fill(0)),selc=new Array(nb).fill(0),bins=Array.from({length:nb},()=>[]);
  grs.forEach((g,gi)=>{for(const r of g.rows){const i=bi(r.v[k]);cnt[gi][i]++;bins[i].push(r)}});
  let ns=0;for(const r of set)if(sel.has(r.i)){selc[bi(r.v[k])]++;ns++}
  const tot=Array.from({length:nb},(_,i)=>cnt.reduce((s,c)=>s+c[i],0)),ymax=Math.max(...tot,1);
  const{x,W,H}=vInit(380),L=50,R=14,T=18,B=40,px=v=>L+(v-a)/(b-a)*(W-L-R),py=v=>H-B-v/ymax*(H-B-T);
  x.font='11px system-ui,sans-serif';x.strokeStyle=css('--ln');x.fillStyle=css('--mut');x.lineWidth=1;x.textBaseline='middle';
  for(let i=0;i<=4;i++){const yv=ymax*i/4;x.beginPath();x.moveTo(L,py(yv));x.lineTo(W-R,py(yv));x.stroke();x.textAlign='right';x.fillText(Math.round(yv),L-6,py(yv))}
  x.textAlign='center';x.textBaseline='top';const fd=(b-a)>20?0:2;
  for(let i=0;i<=5;i++){const v=a+(b-a)*i/5;x.fillText(v.toFixed(fd),px(v),H-B+6)}
  x.fillText($('vProp').selectedOptions[0].text+'  ·  '+set.length.toLocaleString()+' compounds',(L+W-R)/2,H-18);
  for(let i=0;i<nb;i++){
    let base=0;const x0=px(a+i*bw)+1,w=Math.max(1,px(a+(i+1)*bw)-px(a+i*bw)-2);
    grs.forEach((g,gi)=>{const c=cnt[gi][i];if(!c)return;x.fillStyle=grs.length>1?PAL(gi):css('--ac');x.globalAlpha=.85;x.fillRect(x0,py(base+c),w,py(base)-py(base+c));base+=c});
    x.globalAlpha=1;
    if(selc[i]){x.fillStyle=css('--or');x.fillRect(x0+w*.25,py(selc[i]),w*.5,py(0)-py(selc[i]))}
  }
  const sv=set.map(r=>r.v[k]).sort((p,q)=>p-q),md=qtl(sv,.5);
  x.setLineDash([5,4]);x.strokeStyle=css('--pe');x.beginPath();x.moveTo(px(md),T);x.lineTo(px(md),H-B);x.stroke();x.setLineDash([]);
  x.fillStyle=css('--pe');x.textAlign='left';x.textBaseline='top';x.fillText('median '+(+md.toFixed(2)),px(md)+4,T-2);
  if(grs.length>1)legend(x,W,T+10,grs);
  vgeo={type:'hist',W,H,L,R,a,b,nb,bw,bins};
  vlast={type:'hist',k,label:$('vProp').selectedOptions[0].text,a,b,nb,bw,grs,cnt,selc,tot,set,bi,md};
  $('vinfo').textContent='Click a bar to select its compounds (Shift adds to the selection). Orange = currently selected'+(ns?' ('+ns+')':'')+'. Dashed line = median.';
}
function drawBox(){
  const k=$('vProp').value,set=vSet().filter(r=>r.v[k]!=null);
  if(!set.length)return vEmpty('No compounds with a value for this property in the chosen set.');
  const grs=vGroups(set).filter(g=>g.rows.length);let[lo,hi]=mm(set.map(r=>r.v[k]));if(lo===hi){lo-=.5;hi+=.5}
  const pad=(hi-lo)*.06;lo-=pad;hi+=pad;
  const{x,W,H}=vInit(400),L=54,R=14,T=14,B=62,slot=(W-L-R)/grs.length,py=v=>H-B-(v-lo)/(hi-lo)*(H-B-T);
  x.font='11px system-ui,sans-serif';x.strokeStyle=css('--ln');x.fillStyle=css('--mut');x.lineWidth=1;x.textBaseline='middle';
  const fd=(hi-lo)>20?0:2;
  for(let i=0;i<=4;i++){const v=lo+(hi-lo)*i/4;x.beginPath();x.moveTo(L,py(v));x.lineTo(W-R,py(v));x.stroke();x.textAlign='right';x.fillText(v.toFixed(fd),L-6,py(v))}
  const bst=[];
  grs.forEach((g,gi)=>{
    const v=g.rows.map(r=>r.v[k]).sort((p,q)=>p-q),q1=qtl(v,.25),md=qtl(v,.5),q3=qtl(v,.75),iqr=q3-q1,fl=q1-1.5*iqr,fh=q3+1.5*iqr;
    let wl=v[v.length-1],wh=v[0];for(const t of v){if(t>=fl&&t<wl)wl=t;if(t<=fh&&t>wh)wh=t}
    const cx=L+slot*(gi+.5),bw=Math.min(70,slot*.55),col=grs.length>1?PAL(gi):css('--ac');
    x.strokeStyle=col;x.fillStyle=col;x.lineWidth=1.5;
    x.beginPath();x.moveTo(cx,py(wl));x.lineTo(cx,py(q1));x.moveTo(cx,py(q3));x.lineTo(cx,py(wh));x.moveTo(cx-bw/4,py(wl));x.lineTo(cx+bw/4,py(wl));x.moveTo(cx-bw/4,py(wh));x.lineTo(cx+bw/4,py(wh));x.stroke();
    x.globalAlpha=.35;x.fillRect(cx-bw/2,py(q3),bw,Math.max(1,py(q1)-py(q3)));x.globalAlpha=1;x.strokeRect(cx-bw/2,py(q3),bw,Math.max(1,py(q1)-py(q3)));
    x.strokeStyle=css('--or');x.lineWidth=2.5;x.beginPath();x.moveTo(cx-bw/2,py(md));x.lineTo(cx+bw/2,py(md));x.stroke();
    x.fillStyle=col;const out=v.filter(t=>t<wl||t>wh),st=Math.max(1,Math.ceil(out.length/300));
    {const mean=v.reduce((s0,t)=>s0+t,0)/v.length,sd=v.length>1?Math.sqrt(v.reduce((s0,t)=>s0+(t-mean)*(t-mean),0)/(v.length-1)):null;bst.push({group:g.name,n:v.length,min:v[0],q1,median:md,q3,max:v[v.length-1],whisker_low:wl,whisker_high:wh,mean,sd,outliers:out.length})}
    for(let i=0;i<out.length;i+=st){x.beginPath();x.arc(cx,py(out[i]),2.5,0,7);x.fill()}
    x.fillStyle=css('--ink');x.textAlign='center';x.textBaseline='top';
    x.fillText(g.name.length>16?g.name.slice(0,15)+'…':g.name,cx,H-B+8);x.fillStyle=css('--mut');x.fillText('n = '+v.length.toLocaleString(),cx,H-B+22);
    x.fillText('median '+(+md.toFixed(2)),cx,H-B+36);
  });
  x.save();x.translate(12,(T+H-B)/2);x.rotate(-Math.PI/2);x.fillStyle=css('--mut');x.textAlign='center';x.textBaseline='top';x.fillText($('vProp').selectedOptions[0].text,0,0);x.restore();
  vlast={type:'box',k,label:$('vProp').selectedOptions[0].text,grs,stats:bst,set};
  vgeo=null;$('vinfo').textContent='Box = middle 50% of values, orange line = median, whiskers = up to 1.5 × the box height, dots = outliers.';
}
function drawPar(){
  const keys=[...document.querySelectorAll('#vAx input:checked')].map(i=>i.value);
  if(keys.length<2)return vEmpty('Tick at least two properties.');
  const set=vSet();if(!set.length)return vEmpty('No compounds in the chosen set.');
  const rg=keys.map(k=>{let[a,b]=mm(rows.map(r=>r.v[k]).filter(v=>v!=null));if(!isFinite(a)){a=0;b=1}if(a===b){a-=.5;b+=.5}return[a,b]});
  const{x,W,H}=vInit(420),L=40,R=40,T=44,B=30,xs=keys.map((_,i)=>L+i*(W-L-R)/(keys.length-1)),py=t=>H-B-t*(H-B-T);
  const lab=k=>(num.find(c=>c[0]===k)||[k,k])[1];
  const line=(r,col,lw,al)=>{
    x.strokeStyle=col;x.lineWidth=lw;x.globalAlpha=al;x.beginPath();let pen=false;
    keys.forEach((k,i)=>{const v=r.v[k];if(v==null){pen=false;return}const X=xs[i],Y=py((v-rg[i][0])/(rg[i][1]-rg[i][0]));if(pen)x.lineTo(X,Y);else{x.moveTo(X,Y);pen=true}});
    x.stroke();x.globalAlpha=1;
  };
  const cf=colorFn($('pcol').value),base=css('--ac'),stp=set.length>4000?Math.ceil(set.length/4000):1,al=set.length>800?.12:set.length>150?.25:.5;
  for(let i=0;i<set.length;i+=stp){const r=set[i];line(r,cf?cf(r):base,1,al)}
  for(const r of set)if(sel.has(r.i))line(r,css('--or'),2.2,.95);
  x.strokeStyle=css('--mut');x.lineWidth=1;x.font='11px system-ui,sans-serif';x.fillStyle=css('--ink');x.textAlign='center';
  keys.forEach((k,i)=>{
    x.beginPath();x.moveTo(xs[i],T);x.lineTo(xs[i],H-B);x.stroke();
    const l=lab(k);x.textBaseline='bottom';x.fillText(l.length>12?l.slice(0,11)+'…':l,xs[i],T-16);
    x.fillStyle=css('--mut');x.textBaseline='bottom';x.fillText(+rg[i][1].toFixed(1),xs[i],T-3);x.textBaseline='top';x.fillText(+rg[i][0].toFixed(1),xs[i],H-B+4);x.fillStyle=css('--ink');
  });
  vlast={type:'par',keys,set,rg,lab,ck:$('pcol').value};
  vgeo=null;
  $('vinfo').textContent=set.length.toLocaleString()+' compounds'+(stp>1?' (every '+stp+'th line drawn)':'')+'. Each axis runs from the lowest to the highest value in the whole dataset. Line colour follows the colour setting of the Plot card; orange = selected.';
}
function pearson(set,ka,kb){
  let n=0,sx=0,sy=0,sxx=0,syy=0,sxy=0;
  for(const r of set){const p=r.v[ka],q=r.v[kb];if(p==null||q==null)continue;n++;sx+=p;sy+=q;sxx+=p*p;syy+=q*q;sxy+=p*q}
  if(n<3)return{r:null,n};const cv=sxy-sx*sy/n,vx=sxx-sx*sx/n,vy=syy-sy*sy/n;
  return{r:vx>1e-12&&vy>1e-12?cv/Math.sqrt(vx*vy):null,n};
}
function drawCor(){
  const set=vSet();if(set.length<3)return vEmpty('Need at least 3 compounds.');
  const keys=num.map(c=>c[0]).filter(k=>!['sim','cluster','copies'].includes(k)&&!/^pc\d$/.test(k)&&pearson(set,k,k).r!==null);
  if(keys.length<2)return vEmpty('Not enough numeric properties with variation.');
  const n=keys.length,LM=92,TM=92;
  const W0=Math.max(320,Math.min(860,$('vdlg').clientWidth-40)),cell=Math.min(48,(W0-LM-14)/n),H0=TM+cell*n+14;
  const{x,W,H}=vInit(Math.ceil(H0)),lab=k=>(num.find(c=>c[0]===k)||[k,k])[1];
  const M=keys.map(a=>keys.map(b=>pearson(set,a,b)));
  x.fillStyle=css('--el');x.fillRect(LM,TM,cell*n,cell*n);
  for(let i=0;i<n;i++)for(let j=0;j<n;j++){
    const c=M[i][j];if(c.r==null)continue;
    x.fillStyle=c.r>=0?css('--ac'):css('--or');x.globalAlpha=Math.max(.05,Math.min(1,Math.abs(c.r)));x.fillRect(LM+j*cell,TM+i*cell,cell,cell);x.globalAlpha=1;
    if(cell>=30){x.fillStyle=css('--ink');x.font='10px system-ui,sans-serif';x.textAlign='center';x.textBaseline='middle';x.fillText(c.r.toFixed(2),LM+(j+.5)*cell,TM+(i+.5)*cell)}
  }
  x.font='11px system-ui,sans-serif';x.fillStyle=css('--ink');
  keys.forEach((k,i)=>{
    const l=lab(k),t=l.length>13?l.slice(0,12)+'…':l;
    x.textAlign='right';x.textBaseline='middle';x.fillText(t,LM-6,TM+(i+.5)*cell);
    x.save();x.translate(LM+(i+.5)*cell,TM-6);x.rotate(-Math.PI/3);x.textAlign='left';x.textBaseline='middle';x.fillText(t,0,0);x.restore();
  });
  vgeo={type:'cor',W,H,keys,M,cell,LM,TM,lab};
  vlast={type:'cor',keys,M,set,lab};
  $('vinfo').textContent='Pearson correlation over '+set.length.toLocaleString()+' compounds. Teal = positive, orange = negative; stronger colour = stronger link. Hover for details; click a cell to plot those two properties against each other.';
}
function vCtl(){
  const t=vtab,hb=t==='hist'||t==='box';
  $('vProp').hidden=!hb;$('vBinsL').hidden=t!=='hist';$('vGroup').hidden=!hb;$('vAx').hidden=t!=='par';
  document.querySelectorAll('.vtabs button').forEach(b=>b.classList.toggle('on',b.dataset.t===t));
  $('vSumCsv').textContent={hist:'Histogram bins (CSV)',box:'Box plot statistics (CSV)',par:'Axis ranges (CSV)',cor:'Correlation matrix (CSV)'}[t];
}
function drawChart(){if(!$('vdlg').open)return;vCtl();({hist:drawHist,box:drawBox,par:drawPar,cor:drawCor})[vtab]()}
function buildVControls(){
  const pv=$('vProp').value,pg=$('vGroup').value,had=$('vAx').querySelector('input');
  const prev=new Set([...$('vAx').querySelectorAll('input:checked')].map(i=>i.value)),def=new Set(['mw','logp','tpsa','hbd','hba','rot']);
  $('vProp').innerHTML=grp(([k,l])=>`<option value="${esc(k)}">${esc(l)}</option>`);
  if([...$('vProp').options].some(o=>o.value===pv))$('vProp').value=pv;else $('vProp').value='mw';
  $('vGroup').innerHTML='<option value="">No grouping</option>'+(rows.some(r=>r.v.cluster!=null)?'<option value="cluster">Group by cluster</option>':'')+txt.map(k=>`<option value="${esc(k)}">Group by ${esc(k)}</option>`).join('');
  if([...$('vGroup').options].some(o=>o.value===pg))$('vGroup').value=pg;
  $('vAx').innerHTML=num.filter(c=>c[0]!=='sim').map(([k,l])=>`<label><input type="checkbox" value="${esc(k)}" ${(had?prev:def).has(k)?'checked':''}> ${esc(l)}</label>`).join('');
}
$('bCharts').onclick=()=>{
  if(!rows.length){msg('Load compounds first.');return}
  buildVControls();$('vdlg').showModal();drawChart();
};
$('vtabs').addEventListener('click',e=>{const b=e.target.closest('button[data-t]');if(!b)return;vtab=b.dataset.t;drawChart()});
$('vctl').addEventListener('change',drawChart);$('vAx').addEventListener('change',drawChart);
$('vBins').addEventListener('input',()=>{clearTimeout(tmr);tmr=setTimeout(drawChart,300)});
$('vX').onclick=()=>$('vdlg').close();
window.addEventListener('resize',()=>{if($('vdlg').open)drawChart()});
function vPos(e){const c=$('vcv'),r=c.getBoundingClientRect(),sc=r.width/vgeo.W;return{x:(e.clientX-r.left)/sc,y:(e.clientY-r.top)/sc}}
$('vcv').addEventListener('mousemove',e=>{
  if(!vgeo)return;const p=vPos(e);
  if(vgeo.type==='cor'){
    const j=Math.floor((p.x-vgeo.LM)/vgeo.cell),i=Math.floor((p.y-vgeo.TM)/vgeo.cell);
    if(i>=0&&j>=0&&i<vgeo.keys.length&&j<vgeo.keys.length){const c=vgeo.M[i][j];$('vinfo').textContent=vgeo.lab(vgeo.keys[i])+' vs '+vgeo.lab(vgeo.keys[j])+': r = '+(c.r==null?'n/a':c.r.toFixed(3))+' (n = '+c.n.toLocaleString()+'). Click to plot these two.'}
  }else if(vgeo.type==='hist'){
    const i=Math.floor((p.x-vgeo.L)/((vgeo.W-vgeo.L-vgeo.R)/vgeo.nb));
    if(i>=0&&i<vgeo.nb)$('vinfo').textContent='Bin '+(+(vgeo.a+i*vgeo.bw).toFixed(2))+' to '+(+(vgeo.a+(i+1)*vgeo.bw).toFixed(2))+': '+vgeo.bins[i].length.toLocaleString()+' compounds. Click to select them.';
  }
});
$('vcv').addEventListener('click',e=>{
  if(!vgeo)return;const p=vPos(e);
  if(vgeo.type==='cor'){
    const j=Math.floor((p.x-vgeo.LM)/vgeo.cell),i=Math.floor((p.y-vgeo.TM)/vgeo.cell);
    if(i>=0&&j>=0&&i<vgeo.keys.length&&j<vgeo.keys.length&&i!==j){
      $('px').value=vgeo.keys[j];$('py').value=vgeo.keys[i];baseImg=null;openCard('Plot');plot();
      $('vinfo').textContent='Plot axes set to '+vgeo.lab(vgeo.keys[j])+' (x) and '+vgeo.lab(vgeo.keys[i])+' (y). Close this window to see the plot.';
    }
  }else if(vgeo.type==='hist'){
    const i=Math.floor((p.x-vgeo.L)/((vgeo.W-vgeo.L-vgeo.R)/vgeo.nb));
    if(i<0||i>=vgeo.nb)return;
    if(!e.shiftKey)sel=new Set();for(const r of vgeo.bins[i])sel.add(r.i);
    if($('onlySel').checked)refresh();else{table();plot();count()}
    drawChart();
  }
});
/* ---------- chart export for external replotting ---------- */
function svgCtx(W,H){
  const o=[],stk=[],KEYS=['fillStyle','strokeStyle','lineWidth','globalAlpha','font','textAlign','textBaseline'];
  let path=[],circ=[],tf='',dash=[];
  const E=t=>String(t).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/"/g,'&quot;');
  const n=v=>+(+v).toFixed(2);
  const c={fillStyle:'#000',strokeStyle:'#000',lineWidth:1,globalAlpha:1,font:'10px sans-serif',textAlign:'start',textBaseline:'alphabetic'};
  const g=t=>tf?'<g transform="'+tf+'">'+t+'</g>':t;
  const op=()=>c.globalAlpha<1?' opacity="'+n(c.globalAlpha)+'"':'';
  const da=()=>dash.length?' stroke-dasharray="'+dash.join(' ')+'"':'';
  Object.assign(c,{
    save(){const s0={tf,dash:dash.slice()};KEYS.forEach(k=>s0[k]=c[k]);stk.push(s0)},
    restore(){const s0=stk.pop();if(!s0)return;KEYS.forEach(k=>c[k]=s0[k]);tf=s0.tf;dash=s0.dash},
    translate(a,b){tf+=(tf?' ':'')+'translate('+n(a)+' '+n(b)+')'},
    rotate(r){tf+=(tf?' ':'')+'rotate('+n(r*180/Math.PI)+')'},
    setLineDash(a){dash=(a||[]).slice()},
    setTransform(){},
    beginPath(){path=[];circ=[]},
    moveTo(x,y){path.push('M'+n(x)+' '+n(y))},
    lineTo(x,y){path.push('L'+n(x)+' '+n(y))},
    arc(cx,cy,r){circ.push([cx,cy,r])},
    stroke(){
      if(path.length)o.push(g('<path d="'+path.join('')+'" fill="none" stroke="'+E(c.strokeStyle)+'" stroke-width="'+c.lineWidth+'"'+da()+op()+'/>'));
      circ.forEach(q=>o.push(g('<circle cx="'+n(q[0])+'" cy="'+n(q[1])+'" r="'+n(q[2])+'" fill="none" stroke="'+E(c.strokeStyle)+'" stroke-width="'+c.lineWidth+'"'+op()+'/>')));
    },
    fill(){
      if(path.length)o.push(g('<path d="'+path.join('')+'Z" fill="'+E(c.fillStyle)+'"'+op()+'/>'));
      circ.forEach(q=>o.push(g('<circle cx="'+n(q[0])+'" cy="'+n(q[1])+'" r="'+n(q[2])+'" fill="'+E(c.fillStyle)+'"'+op()+'/>')));
    },
    fillRect(x,y,w,h){o.push(g('<rect x="'+n(x)+'" y="'+n(y)+'" width="'+n(w)+'" height="'+n(h)+'" fill="'+E(c.fillStyle)+'"'+op()+'/>'))},
    strokeRect(x,y,w,h){o.push(g('<rect x="'+n(x)+'" y="'+n(y)+'" width="'+n(w)+'" height="'+n(h)+'" fill="none" stroke="'+E(c.strokeStyle)+'" stroke-width="'+c.lineWidth+'"'+op()+'/>'))},
    fillText(t,x,y){
      const m=/(\d+(?:\.\d+)?)px\s+(.*)$/.exec(c.font)||[0,10,'sans-serif'];
      const an={left:'start',start:'start',center:'middle',right:'end',end:'end'}[c.textAlign]||'start';
      const dy={top:'0.8em',hanging:'0.8em',middle:'0.35em',bottom:'-0.2em'}[c.textBaseline]||'0';
      o.push(g('<text x="'+n(x)+'" y="'+n(y)+'" dy="'+dy+'" text-anchor="'+an+'" font-size="'+m[1]+'" font-family="'+E(m[2])+'" fill="'+E(c.fillStyle)+'"'+op()+'>'+E(t)+'</text>'));
    },
    svg(){return '<?xml version="1.0" encoding="UTF-8"?>\n<svg xmlns="http://www.w3.org/2000/svg" width="'+W+'" height="'+H+'" viewBox="0 0 '+W+' '+H+'">\n'+o.join('\n')+'\n</svg>\n'}
  });
  return c;
}
function vSvgText(light){
  const root=document.documentElement,th=root.dataset.theme,sg=vgeo,sl=vlast;
  if(light)root.dataset.theme='light';
  vrec={};let r;
  try{({hist:drawHist,box:drawBox,par:drawPar,cor:drawCor})[vtab]()}finally{r=vrec;vrec=null;if(light)root.dataset.theme=th;vgeo=sg;vlast=sl;drawChart()}
  return r&&r.x&&vlast?r.x.svg():null;
}
const qc=t=>{t=t==null?'':String(t);return /[",\n\r]/.test(t)?'"'+t.replace(/"/g,'""')+'"':t};
const toCsv=(h,rs)=>[h].concat(rs).map(r=>r.map(qc).join(',')).join('\r\n')+'\r\n';
const fv=v=>v==null||typeof v==='number'&&!isFinite(v)?'':typeof v==='number'?+v.toPrecision(10):v;
function vTables(){
  const L=vlast;if(!L)return null;
  const lab=k=>(num.find(c=>c[0]===k)||[k,k])[1],grouped=$('vGroup').value!=='',gcol=grouped?['group']:[];
  const base=r=>[r.name||'',r.smi];
  let sum,raw,title,settings;
  if(L.type==='hist'){
    const N=L.set.length,multi=L.grs.length>1;let cum=0;
    sum={h:['bin','lower','upper','center',...(multi?L.grs.map(g=>'count: '+g.name):[]),'count','selected','fraction','density','cumulative_count','cumulative_fraction'],rows:[]};
    for(let i=0;i<L.nb;i++){
      const lo=L.a+i*L.bw,hi=L.a+(i+1)*L.bw;cum+=L.tot[i];
      sum.rows.push([i+1,fv(lo),fv(hi),fv((lo+hi)/2),...(multi?L.cnt.map(c=>c[i]):[]),L.tot[i],L.selc[i],fv(L.tot[i]/N),fv(L.tot[i]/(N*L.bw)),cum,fv(cum/N)]);
    }
    raw={h:['name','smiles',...gcol,L.k,'bin','selected'],rows:[]};
    L.grs.forEach(g=>{for(const r of g.rows)raw.rows.push([...base(r),...(grouped?[g.name]:[]),fv(r.v[L.k]),L.bi(r.v[L.k])+1,sel.has(r.i)?1:0])});
    title=L.label+' histogram';settings={property:L.k,bins:L.nb,bin_width:L.bw,range:[L.a,L.b],median:L.md,bin_rule:'bins are [lower, upper); the last bin includes its upper edge'};
  }else if(L.type==='box'){
    sum={h:['group','n','min','q1','median','q3','max','whisker_low','whisker_high','mean','sd','outliers'],rows:L.stats.map(s0=>[s0.group,s0.n,...['min','q1','median','q3','max','whisker_low','whisker_high','mean','sd'].map(k=>fv(s0[k])),s0.outliers])};
    raw={h:['name','smiles',...gcol,L.k,'selected'],rows:[]};
    L.grs.forEach(g=>{for(const r of g.rows)raw.rows.push([...base(r),...(grouped?[g.name]:[]),fv(r.v[L.k]),sel.has(r.i)?1:0])});
    title=L.label+' box plot';settings={property:L.k,whiskers:'1.5 x IQR, drawn to the most extreme value inside the fence'};
  }else if(L.type==='par'){
    sum={h:['axis','key','axis_min','axis_max','n','mean'],rows:L.keys.map((k,i)=>{const v=L.set.map(r=>r.v[k]).filter(t=>t!=null);return[lab(k),k,fv(L.rg[i][0]),fv(L.rg[i][1]),v.length,v.length?fv(v.reduce((a,b)=>a+b,0)/v.length):'']})};
    const ck=L.ck&&L.ck!=='none'&&L.ck!=='cluster'&&num.some(c=>c[0]===L.ck)&&!L.keys.includes(L.ck)?L.ck:null;
    raw={h:['name','smiles',...L.keys,...(ck?[ck]:[]),'selected'],rows:L.set.map(r=>[...base(r),...L.keys.map(k=>fv(r.v[k])),...(ck?[fv(r.v[ck])]:[]),sel.has(r.i)?1:0])};
    title='Parallel coordinates';settings={axes:L.keys,note:'each axis is scaled from its minimum to its maximum over the whole dataset'};
  }else{
    sum={h:['',...L.keys.map(lab)],rows:L.keys.map((k,i)=>[lab(k),...L.M[i].map(c=>c.r==null?'':fv(c.r))])};
    raw={h:['name','smiles',...L.keys,'selected'],rows:L.set.map(r=>[...base(r),...L.keys.map(k=>fv(r.v[k])),sel.has(r.i)?1:0])};
    title='Correlation (Pearson r)';settings={keys:L.keys,pair_counts:L.M.map(row=>row.map(c=>c.n))};
  }
  return{sum,raw,title,settings};
}
const vBase=()=>'moltable-'+vtab+(vlast&&vlast.k?'-'+vlast.k:'');
function vNeed(){if(!vlast||!vlast.type){msg('Nothing to export yet. Draw a chart first.');return null}return vTables()}
const dlCsv=(t,name)=>dl(new Blob(['\ufeff'+t],{type:'text/csv;charset=utf-8'}),name);
$('vSumCsv').onclick=()=>{const t=vNeed();if(t)dlCsv(toCsv(t.sum.h,t.sum.rows),vBase()+'-'+(vtab==='hist'?'bins':vtab==='box'?'stats':vtab==='cor'?'matrix':'axes')+'.csv')};
$('vRawCsv').onclick=()=>{const t=vNeed();if(t)dlCsv(toCsv(t.raw.h,t.raw.rows),vBase()+'-values.csv')};
$('vJson').onclick=()=>{
  const t=vNeed();if(!t)return;
  const o=(h,rs)=>({columns:h,rows:rs}),j={tool:'MolTable',chart:vtab,title:t.title,exported:new Date().toISOString(),scope:$('vScope').value==='sel'?'selected compounds':'compounds shown in the table',group_by:$('vGroup').value||null,settings:t.settings,chart_data:o(t.sum.h,t.sum.rows),compound_values:o(t.raw.h,t.raw.rows)};
  dl(new Blob([JSON.stringify(j)],{type:'application/json'}),vBase()+'.json');
};
const vSvgGo=light=>{const t=vSvgText(light);if(!t){msg('Nothing to export yet. Draw a chart first.');return}dl(new Blob([t],{type:'image/svg+xml'}),vBase()+(light?'-light':'')+'.svg')};
$('vSvgL').onclick=()=>vSvgGo(true);$('vSvgC').onclick=()=>vSvgGo(false);
$('vPy').onclick=()=>{
  const t=vNeed();if(!t)return;const L=vlast;
  const emb=csv=>'"""\\\n'+csv.replace(/\\/g,'\\\\').replace(/"""/g,'\\"\\"\\"')+'"""';
  const hd='# '+t.title+' - exported from MolTable on '+new Date().toISOString().slice(0,10)+'\n# Needs: pip install pandas matplotlib\nimport io\nimport pandas as pd\nimport matplotlib.pyplot as plt\n\n';
  let py;
  if(L.type==='hist'){
    py=hd+'DATA = '+emb(toCsv(t.sum.h,t.sum.rows))+'\ndf = pd.read_csv(io.StringIO(DATA))\ngroups = [c for c in df.columns if c.startswith("count: ")] or ["count"]\nfig, ax = plt.subplots(figsize=(8, 4.5))\nbottom = 0\nfor col in groups:\n    ax.bar(df["lower"], df[col], width=df["upper"] - df["lower"], align="edge", bottom=bottom, edgecolor="white", label=col.replace("count: ", ""))\n    bottom = bottom + df[col]\nif len(groups) > 1:\n    ax.legend(frameon=False)\nax.set_xlabel('+JSON.stringify(L.label)+')\nax.set_ylabel("Compounds")\nfor s in ("top", "right"):\n    ax.spines[s].set_visible(False)\nfig.tight_layout()\nfig.savefig("histogram.png", dpi=300)\nplt.show()\n';
  }else if(L.type==='box'){
    py=hd+'DATA = '+emb(toCsv(t.sum.h,t.sum.rows))+'\ndf = pd.read_csv(io.StringIO(DATA))\nstats = [dict(label=str(r.group), med=r.median, q1=r.q1, q3=r.q3, whislo=r.whisker_low, whishi=r.whisker_high, fliers=[]) for r in df.itertuples()]\nfig, ax = plt.subplots(figsize=(7, 4.5))\nax.bxp(stats, showfliers=False)\nax.set_ylabel('+JSON.stringify(L.label)+')\nfor s in ("top", "right"):\n    ax.spines[s].set_visible(False)\nfig.tight_layout()\nfig.savefig("boxplot.png", dpi=300)\nplt.show()\n# Outlier counts are in the "outliers" column; export "Compound values (CSV)" if you want the individual points.\n';
  }else if(L.type==='par'){
    py=hd+'DATA = '+emb(toCsv(t.raw.h,t.raw.rows))+'\ndf = pd.read_csv(io.StringIO(DATA))\naxes = '+JSON.stringify(L.keys)+'\nnorm = (df[axes] - df[axes].min()) / (df[axes].max() - df[axes].min())\nfig, ax = plt.subplots(figsize=(8, 4.5))\nfor i in df.index:\n    ax.plot(range(len(axes)), norm.loc[i], color="#2EC4B6" if not df.loc[i, "selected"] else "#FD7B41", alpha=0.15 if not df.loc[i, "selected"] else 0.9, lw=1)\nax.set_xticks(range(len(axes)))\nax.set_xticklabels(axes)\nax.set_ylabel("scaled value (0 = min, 1 = max)")\nfig.tight_layout()\nfig.savefig("parallel.png", dpi=300)\nplt.show()\n';
  }else{
    py=hd+'DATA = '+emb(toCsv(t.sum.h,t.sum.rows))+'\ndf = pd.read_csv(io.StringIO(DATA), index_col=0)\nfig, ax = plt.subplots(figsize=(7, 6))\nim = ax.imshow(df.values, cmap="RdBu_r", vmin=-1, vmax=1)\nax.set_xticks(range(len(df.columns)))\nax.set_xticklabels(df.columns, rotation=60, ha="right")\nax.set_yticks(range(len(df.index)))\nax.set_yticklabels(df.index)\nfor i in range(len(df.index)):\n    for j in range(len(df.columns)):\n        v = df.iat[i, j]\n        if pd.notna(v):\n            ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=7)\nfig.colorbar(im, label="Pearson r")\nfig.tight_layout()\nfig.savefig("correlation.png", dpi=300)\nplt.show()\n';
  }
  dl(new Blob([py],{type:'text/x-python'}),vBase()+'.py');
};
$('vExp').addEventListener('click',e=>{if(e.target.closest('.mp button'))setTimeout(()=>{$('vExp').open=false},60)});
$('vdlg').addEventListener('close',()=>{$('vExp').open=false});

function savePng(canvas,name){
  if(!canvas.width){msg('Nothing to save yet.');return}
  const t=document.createElement('canvas');t.width=canvas.width;t.height=canvas.height;const c=t.getContext('2d');
  c.fillStyle=css('--sf');c.fillRect(0,0,t.width,t.height);c.drawImage(canvas,0,0);
  t.toBlob(b=>{const a=document.createElement('a');a.href=URL.createObjectURL(b);a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000)});
}
$('vPng').onclick=()=>savePng($('vcv'),'moltable-chart.png');
$('bPlotPng').onclick=()=>savePng(cv,'moltable-plot.png');
function plotSvg(){
  const xk=$('px').value,yk=$('py').value;
  if(!rows.length||!xk||!yk){msg('Nothing to save yet.');return}
  const W=cv.clientWidth||480,H0=cv.clientHeight||300;
  const ext=k=>{let a=1e99,b=-1e99;for(const r of rows){const v=r.v[k];if(v!=null){a=Math.min(a,v);b=Math.max(b,v)}}if(a===b){a-=1;b+=1}const p=(b-a)*.05;return[a-p,b+p]};
  const[x0,x1]=ext(xk),[y0,y1]=ext(yk),L=42,B=28,T=8,R=10;
  const mut=css('--mut'),ln=css('--ln'),ac=css('--or'),hl=css('--ac'),ink=css('--ink'),bg=css('--sf');
  const{cc,lg}=plotCc($('pcol').value,mut),H=H0+(lg?18:0),HP=H0;
  const sx=v=>L+(v-x0)/(x1-x0)*(W-L-R),sy=v=>HP-B-(v-y0)/(y1-y0)*(HP-B-T),n=v=>+v.toFixed(1);
  const o=[`<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" font-family="system-ui,-apple-system,Segoe UI,sans-serif" font-size="11">`,
    `<title>${esc($('py').selectedOptions[0].text)} vs ${esc($('px').selectedOptions[0].text)}</title><rect width="${W}" height="${H}" fill="${bg}"/>`];
  const fx=Math.abs(x1-x0)>20?0:1,fy=Math.abs(y1-y0)>20?0:1;
  o.push(`<g stroke="${ln}" stroke-width="1" fill="none">`);
  for(let i=0;i<=4;i++){const xv=x0+(x1-x0)*i/4,yv=y0+(y1-y0)*i/4;o.push(`<path d="M${n(sx(xv))} ${T}V${HP-B}M${L} ${n(sy(yv))}H${W-R}"/>`)}
  o.push('</g>',`<g fill="${mut}">`);
  for(let i=0;i<=4;i++){const xv=x0+(x1-x0)*i/4,yv=y0+(y1-y0)*i/4;
    o.push(`<text x="${n(sx(xv))}" y="${HP-B+13}" text-anchor="middle">${xv.toFixed(fx)}</text><text x="${L-5}" y="${n(sy(yv)+4)}" text-anchor="end">${yv.toFixed(fy)}</text>`)}
  o.push(`<text x="${(L+W-R)/2}" y="${HP-3}" text-anchor="middle">${esc($('px').selectedOptions[0].text)}</text>`,
    `<text transform="translate(10 ${(T+HP-B)/2}) rotate(-90)" text-anchor="middle">${esc($('py').selectedOptions[0].text)}</text>`);
  if(lg)o.push(`<text x="${L}" y="${H-5}">${esc(lg)}</text>`);
  o.push('</g>');
  const inV=new Set(view.map(r=>r.i)),big=rows.length>4000;
  if(view.length<rows.length){o.push(`<g fill="${mut}" fill-opacity=".18">`);for(const r of rows)if(!inV.has(r.i)&&r.v[xk]!=null&&r.v[yk]!=null)o.push(`<circle cx="${n(sx(r.v[xk]))}" cy="${n(sy(r.v[yk]))}" r="3"/>`);o.push('</g>')}
  o.push('<g fill-opacity=".85">');
  for(const r of view){
    if(r.v[xk]==null||r.v[yk]==null)continue;
    const on=sel.has(r.i),c=cc?cc(r):(on?hl:ac),x=n(sx(r.v[xk])),y=n(sy(r.v[yk]));
    if(big&&!on)o.push(`<rect x="${n(x-1.5)}" y="${n(y-1.5)}" width="3" height="3" fill="${c}"/>`);
    else o.push(`<circle cx="${x}" cy="${y}" r="${on?5:3.5}" fill="${c}"/>`);
    if(cc&&on)o.push(`<circle cx="${x}" cy="${y}" r="6.5" fill="none" stroke="${ink}" stroke-width="1.5"/>`);
  }
  o.push('</g></svg>');
  dl(new Blob([o.join('\n')],{type:'image/svg+xml'}),'moltable-plot.svg');
  msg('Saved moltable-plot.svg ('+view.length.toLocaleString()+' compounds shown).');
}
$('bPlotSvg').onclick=plotSvg;
