/* MolTable: Helpers ($, esc, css), constants, the sample set and the shared state (rows, view, selection, filters).
   Part of the application, loaded in numbered order from index.html. */

const $=id=>document.getElementById(id);
const esc=s=>String(s==null?'':s).replace(/[&<>"]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[c]));
const css=n=>getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const BASE=[['mw','MW',1],['logp','logP',2],['logs','logS',2],['tpsa','TPSA',1],['hbd','HBD',0],['hba','HBA',0],['rot','RotB',0]];
const DPN=[['qed','QED',2],['fsp3','Fsp3',2],['heavy','Heavy atoms',0],['rings','Rings',0],['arom','Arom. rings',0],['chg','Net charge',0],['lip','Lipinski viol.',0],['veb','Veber viol.',0],['egan','Egan viol.',0],['gho','Ghose viol. (no MR)',0],['mue','Muegge viol.',0],['ro3','Rule-of-3 viol.',0],['aint','Interference alerts',0],['area','Reactive alerts',0],['acus','Custom alerts',0]];
const DPK=DPN.map(d=>d[0]);
let alertSel='',dpBusy=false,dpDone=false,resumeSess=null;
const SAMPLE=`CC(=O)Oc1ccccc1C(=O)O Aspirin
Cn1cnc2c1c(=O)n(C)c(=O)n2C Caffeine
CC(C)Cc1ccc(cc1)C(C)C(=O)O Ibuprofen
CC(=O)Nc1ccc(O)cc1 Paracetamol
CN(C)C(=N)NC(=N)N Metformin
CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc21 Diazepam
CN1CCC23C4C1CC5=C2C(=C(C=C5)O)OC3C(C=C4)O Morphine
CCCc1nn(C)c2c1nc([nH]c2=O)-c1cc(ccc1OCC)S(=O)(=O)N1CCN(C)CC1 Sildenafil
OC(=O)C1=CN(C2CC2)c2cc(N3CCNCC3)c(F)cc2C1=O Ciprofloxacin
CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CCC(O)CC(O)CC(=O)O Atorvastatin
COc1ccc2[nH]c(nc2c1)S(=O)Cc1ncc(C)c(OC)c1C Omeprazole
CC(C)NCC(O)COc1cccc2ccccc12 Propranolol
Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(n1)-c1cccnc1 Imatinib
CC(=O)CC(c1ccccc1)c1c(O)c2ccccc2oc1=O Warfarin
NCCc1ccc(O)c(O)c1 Dopamine`;

let clusSel=0,clusInfo=null,aBusy=false,mat=null,lastReport=null,dupInfo=null,qBusy=false;
let num=[],txt=[],rows=[],view=[],sel=new Set(),fl={},sk=null,sd=1,page=0,subKey='',subHit=null;
const PS=50;

function etaTxt(st,done,total){
  const el=(performance.now()-st)/1000;if(done<20||el<2)return '';
  const left=el/done*(total-done);if(left<1)return '';
  return ' · about '+(left>=60?Math.floor(left/60)+' min '+Math.round(left%60)+' s':Math.round(left)+' s')+' left';
}
let loadBusy=false,loadAbort=false;
function msg(t){$('msg').innerHTML=t?'<p>'+esc(t)+(loadBusy?' <button id="bCancelLoad" class="p">Cancel</button>':'')+'</p>':''}
