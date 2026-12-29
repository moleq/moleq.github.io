/* MolTable: The light/dark theme button.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- light / dark theme ---------- */
function paintTheme(){const l=document.documentElement.dataset.theme==='light',b=$('bTheme');b.textContent=l?'☾ Dark':'☀ Light';b.title=l?'Switch to the dark theme':'Switch to the light theme'}
$('bTheme').onclick=()=>{
  const t=document.documentElement.dataset.theme==='light'?'dark':'light';
  document.documentElement.dataset.theme=t;try{localStorage.setItem('moltheme',t)}catch(e){}
  paintTheme();plot();drawChart();
};
paintTheme();
