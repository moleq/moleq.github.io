/* MolTable: loading screen. Hides it once the whole page has loaded, or shows an error if the chemistry library is missing. */

/* ---------- loading screen: hide it once the whole page has loaded ---------- */
(function(){
  const boot=document.getElementById('boot');if(!boot)return;
  const finish=()=>{boot.classList.add('done');boot.setAttribute('aria-busy','false');setTimeout(()=>boot.remove(),400)};
  const ready=()=>{
    if(window.OCL){requestAnimationFrame(()=>requestAnimationFrame(finish));return}
    /* the chemistry library did not arrive: say so instead of showing a broken page */
    const w=boot.querySelector('.wait'),e=boot.querySelector('.err');
    if(w)w.hidden=true;if(e)e.hidden=false;
    const r=boot.querySelector('.reload'),c=boot.querySelector('.cont');
    if(r)r.onclick=()=>location.reload();
    if(c)c.onclick=finish;
  };
  if(document.readyState==='complete')ready();else window.addEventListener('load',ready);
})();
