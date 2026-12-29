/* MolTable: MPO desirability score.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- MPO desirability score ---------- */
const MPO_P={lead:{mw:[150,250,350,450,1],logp:[-1,1,3,4.5,1],tpsa:[20,40,90,130,1],hbd:[-1,0,2,4,.5],rot:[-1,0,6,10,.5]},
 cns:{mw:[150,200,360,500,1],logp:[-1,1,3,5,1],tpsa:[0,20,60,120,1.5],hbd:[-1,0,1,3,1.5],rot:[-1,0,5,9,.5]},
 oral:{mw:[150,200,450,600,1],logp:[-2,0,4,6,1],tpsa:[0,20,110,160,1],hbd:[-1,0,4,7,.5],rot:[-1,0,8,12,.5]}};
function mpoFill(){
  const p=MPO_P[$('mpoP').value],o='<option value="">(none)</option>'+num.map(c=>`<option value="${esc(c[0])}">${esc(c[1])}</option>`).join(''),keys=Object.keys(p);
  $('mpoT').tBodies[0].innerHTML=Array.from({length:6},(_,i)=>{const k=keys[i],v=p[k]||['','','','',''];
    return `<tr><td><select>${o}</select></td>`+v.map(x=>`<td><input type="number" step="any" value="${x}" style="width:70px"></td>`).join('')+'</tr>'}).join('');
  [...$('mpoT').tBodies[0].rows].forEach((tr,i)=>{if(keys[i]&&num.some(c=>c[0]===keys[i]))tr.querySelector('select').value=keys[i]});
}
function mpoCalc(){
  const P=[...$('mpoT').tBodies[0].rows].map(tr=>{const s=tr.querySelector('select').value,v=[...tr.querySelectorAll('input')].map(i=>parseFloat(i.value));return s&&v.every(isFinite)&&v[0]<=v[1]&&v[1]<=v[2]&&v[2]<=v[3]&&v[4]>0?{k:s,v}:null}).filter(Boolean);
  if(!P.length){$('mpoI').textContent='Pick at least one property and check that its limits run in order from low to high.';return}
  const des=(x,[a,b,c,d])=>x>=b&&x<=c?1:x<=a||x>=d?0:x<b?(x-a)/(b-a):(d-x)/(d-c);let n=0;
  for(const r of rows){let s=0,w=0;for(const p of P){const x=r.v[p.k];if(x==null||!isFinite(x))continue;s+=p.v[4]*des(x,p.v);w+=p.v[4]}r.v.mpo=w?s/w:null;if(w)n++}
  addCols([['mpo','MPO',2]]);refresh();
  $('mpoI').textContent='MPO added for '+n.toLocaleString()+' of '+rows.length.toLocaleString()+' compounds. Sort, filter or colour by the new MPO column. Running it again overwrites the values.';
}
$('bMpo').onclick=()=>{if(!rows.length){msg('Load compounds first.');return}mpoFill();$('mpodlg').showModal()};
$('mpoP').onchange=mpoFill;$('mpoGo').onclick=mpoCalc;$('mpoX').onclick=()=>$('mpodlg').close();
/* pivot: group by a numeric column in 5 equal-width bins */
