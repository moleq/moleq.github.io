/* MolTable: The linked scatter plot and drag-to-select.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- scatter plot with brush selection ---------- */
const cv=$('plot'),cx=cv.getContext('2d');let pts=[],br=null,baseImg=null;
function plotCc(ck,mut){let cc=null,lg='';
  if(ck){
    if(ck==='cluster'){cc=r=>r.v.cluster==null?mut:`hsl(${(r.v.cluster*137.5)%360},65%,58%)`;lg='Colour: one hue per cluster; grey = not clustered.'}
    else{let a=1e99,b=-1e99;for(const r of rows){const v=r.v[ck];if(v!=null){a=Math.min(a,v);b=Math.max(b,v)}}
      const sp=b>a?b-a:1;cc=r=>r.v[ck]==null?mut:(window.ccHas&&ccHas(ck)?(ccCss(ck,r.v[ck])||mut):`hsl(${220-190*((r.v[ck]-a)/sp)},75%,55%)`);
      lg='Colour: '+$('pcol').selectedOptions[0].text.replace('Colour: ','')+', '+(+a.toFixed(2))+' (blue) to '+(+b.toFixed(2))+' (orange).';if(window.ccHas&&ccHas(ck))lg='Colour: '+$('pcol').selectedOptions[0].text.replace('Colour: ','')+' (column colouring rule; grey = rule not met).'}
  }
  return{cc,lg};
}
function plot(){
  if(!cv.clientWidth)return;
  const W=cv.clientWidth,H=cv.clientHeight,d=window.devicePixelRatio||1;
  if(drag&&baseImg&&baseImg.width===Math.floor(W*d)){cx.setTransform(1,0,0,1,0,0);cx.clearRect(0,0,cv.width,cv.height);cx.drawImage(baseImg,0,0);cx.setTransform(d,0,0,d,0,0);brushDraw();return}
  cv.width=W*d;cv.height=H*d;cx.setTransform(d,0,0,d,0,0);cx.clearRect(0,0,W,H);pts=[];
  const xk=$('px').value,yk=$('py').value;if(!rows.length||!xk)return;
  const ext=k=>{let a=1e99,b=-1e99;for(const r of rows){const v=r.v[k];if(v!=null){a=Math.min(a,v);b=Math.max(b,v)}}if(a===b){a-=1;b+=1}const p=(b-a)*.05;return[a-p,b+p]};
  const[x0,x1]=ext(xk),[y0,y1]=ext(yk),L=42,B=28,T=8,R=10;
  const sx=v=>L+(v-x0)/(x1-x0)*(W-L-R),sy=v=>H-B-(v-y0)/(y1-y0)*(H-B-T);
  const ln=css('--ln'),mut=css('--mut'),ac=css('--or'),hl=css('--ac');
  cx.strokeStyle=ln;cx.fillStyle=mut;cx.font='11px system-ui,sans-serif';cx.lineWidth=1;
  for(let i=0;i<=4;i++){
    const xv=x0+(x1-x0)*i/4,yv=y0+(y1-y0)*i/4,fx=Math.abs(x1-x0)>20?0:1,fy=Math.abs(y1-y0)>20?0:1;
    cx.beginPath();cx.moveTo(sx(xv),T);cx.lineTo(sx(xv),H-B);cx.moveTo(L,sy(yv));cx.lineTo(W-R,sy(yv));cx.stroke();
    cx.textAlign='center';cx.fillText(xv.toFixed(fx),sx(xv),H-B+13);
    cx.textAlign='right';cx.fillText(yv.toFixed(fy),L-5,sy(yv)+4);
  }
  cx.textAlign='center';cx.fillText($('px').selectedOptions[0].text,(L+W-R)/2,H-3);
  cx.save();cx.translate(10,(T+H-B)/2);cx.rotate(-Math.PI/2);cx.fillText($('py').selectedOptions[0].text,0,0);cx.restore();
  const inV=new Set(view.map(r=>r.i));
  const ck=$('pcol').value,pc=plotCc(ck,mut);let cc=pc.cc,lg=pc.lg;
  $('plegend').textContent=lg;
  const big=rows.length>4000;
  const dot=(r,c,s)=>{const x=sx(r.v[xk]),y=sy(r.v[yk]);cx.fillStyle=c;if(big&&s<4)cx.fillRect(x-1.5,y-1.5,3,3);else{cx.beginPath();cx.arc(x,y,s,0,7);cx.fill()}return[x,y]};
  cx.globalAlpha=.18;if(view.length<rows.length)for(const r of rows)if(!inV.has(r.i)&&r.v[xk]!=null&&r.v[yk]!=null)dot(r,mut,3);
  cx.globalAlpha=.85;
  for(const r of view){if(r.v[xk]==null||r.v[yk]==null)continue;const s=sel.has(r.i);const[x,y]=dot(r,cc?cc(r):(s?hl:ac),s?5:3.5);if(cc&&s){cx.strokeStyle=css('--ink');cx.lineWidth=1.5;cx.beginPath();cx.arc(x,y,6.5,0,7);cx.stroke()}pts.push({r,x,y})}
  cx.globalAlpha=1;
  const bc=document.createElement('canvas');bc.width=cv.width;bc.height=cv.height;bc.getContext('2d').drawImage(cv,0,0);baseImg=bc;
  brushDraw();
}
function brushDraw(){
  if(!br)return;const hl=css('--ac');
  cx.strokeStyle=hl;cx.fillStyle=hl;cx.globalAlpha=.12;cx.fillRect(br.x0,br.y0,br.x1-br.x0,br.y1-br.y0);cx.globalAlpha=1;cx.strokeRect(br.x0,br.y0,br.x1-br.x0,br.y1-br.y0);
}
let drag=null;
cv.addEventListener('pointerdown',e=>{cv.setPointerCapture(e.pointerId);drag={x:e.offsetX,y:e.offsetY};br={x0:e.offsetX,y0:e.offsetY,x1:e.offsetX,y1:e.offsetY}});
cv.addEventListener('pointermove',e=>{if(!drag)return;br={x0:Math.min(drag.x,e.offsetX),y0:Math.min(drag.y,e.offsetY),x1:Math.max(drag.x,e.offsetX),y1:Math.max(drag.y,e.offsetY)};plot()});
cv.addEventListener('pointerup',e=>{
  if(!drag)return;
  const b=br,small=(b.x1-b.x0)<4&&(b.y1-b.y0)<4;drag=null;br=null;
  if(small){
    let best=null,bd=81;for(const p of pts){const dd=(p.x-e.offsetX)**2+(p.y-e.offsetY)**2;if(dd<bd){bd=dd;best=p}}
    if(best){sel.has(best.r.i)?sel.delete(best.r.i):sel.add(best.r.i)}else if(!e.shiftKey)sel=new Set();
  }else{
    if(!e.shiftKey)sel=new Set();
    for(const p of pts)if(p.x>=b.x0&&p.x<=b.x1&&p.y>=b.y0&&p.y<=b.y1)sel.add(p.r.i);
  }
  if($('onlySel').checked)refresh();else{table();plot();count()}
});
window.addEventListener('resize',plot);
