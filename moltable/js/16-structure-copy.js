/* MolTable: Copy a structure as an image or a Molfile.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- copy structure as image or Molfile ---------- */
function dl(blob,name){const a=document.createElement('a');a.href=URL.createObjectURL(blob);a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),2000)}
function pngOf(i){
  return new Promise((res,rej)=>{
    let svg=OCL.Molecule.fromSmiles(rows[i].smi).toSVG(320,240);
    if(!/xmlns=/.test(svg))svg=svg.replace('<svg','<svg xmlns="http://www.w3.org/2000/svg"');
    const im=new Image();
    im.onload=()=>{const c=document.createElement('canvas');c.width=960;c.height=720;const g=c.getContext('2d');g.fillStyle='#fff';g.fillRect(0,0,960,720);g.drawImage(im,0,0,960,720);c.toBlob(b=>b?res(b):rej(new Error('no image')),'image/png')};
    im.onerror=()=>rej(new Error('render failed'));
    im.src='data:image/svg+xml;charset=utf-8,'+encodeURIComponent(svg);
  });
}
const flash=(b,t)=>{if(!b.dataset.o)b.dataset.o=b.textContent;b.textContent=t;setTimeout(()=>{b.textContent=b.dataset.o},1500)};
$('detail').addEventListener('click',async e=>{
  const id=e.target.id;if((id!=='dImg'&&id!=='dMol')||cur<0)return;
  const b=e.target,r=rows[cur],nm=(r.name||'compound-'+(cur+1)).replace(/[^\w.-]+/g,'_');
  if(id==='dImg'){
    try{
      if(!navigator.clipboard||!window.ClipboardItem)throw 0;
      await navigator.clipboard.write([new ClipboardItem({'image/png':pngOf(cur)})]);flash(b,'Copied');
    }catch(x){try{dl(await pngOf(cur),nm+'.png');flash(b,'Saved PNG')}catch(y){flash(b,'Failed')}}
  }else{
    let mb='';
    try{const m=OCL.Molecule.fromSmiles(r.smi);try{m.inventCoordinates()}catch(x){}const L=m.toMolfile().split(/\r?\n/);L[0]=(r.name||'Compound '+(cur+1)).replace(/[\r\n]+/g,' ');mb=L.join('\n')}catch(x){flash(b,'Failed');return}
    try{await navigator.clipboard.writeText(mb);flash(b,'Copied')}catch(x){dl(new Blob([mb],{type:'chemical/x-mdl-molfile'}),nm+'.mol');flash(b,'Saved .mol')}
  }
});
