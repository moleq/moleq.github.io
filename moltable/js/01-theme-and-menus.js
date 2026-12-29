/* MolTable: Light/dark theme at start-up and the Analyze/More header menus.
   Part of the application, loaded in numbered order from index.html. */

(function(){var t=null;try{t=localStorage.getItem("moltheme")}catch(e){}if(!t)t=matchMedia("(prefers-color-scheme: light)").matches?"light":"dark";document.documentElement.dataset.theme=t})()
;
(function(){var ms=[document.getElementById('mmenu'),document.getElementById('amenu')];document.addEventListener('click',function(e){ms.forEach(function(m){if(!m.open)return;if(!m.contains(e.target)||(e.target.closest('.mp')&&!e.target.matches('.mp')))setTimeout(function(){m.open=false},250)})});document.addEventListener('keydown',function(e){if(e.key==='Escape')ms.forEach(function(m){m.open=false})});ms.forEach(function(m){m.addEventListener('toggle',function(){if(m.open)ms.forEach(function(o){if(o!==m)o.open=false})})})})()
