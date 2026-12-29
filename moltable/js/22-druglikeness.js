/* MolTable: Drug-likeness rules, structural alerts, QED and graph-derived counts.
   Part of the application, loaded in numbered order from index.html. */

/* ---------- drug-likeness: pattern matcher, alerts, QED, rules (pure functions) ---------- */
const ELZ={H:1,Li:3,B:5,C:6,N:7,O:8,F:9,Na:11,Mg:12,Al:13,Si:14,P:15,S:16,Cl:17,Ca:20,Ti:22,Cr:24,Mn:25,Fe:26,Co:27,Ni:28,Cu:29,Zn:30,Ge:32,As:33,Se:34,Br:35,Pd:46,Ag:47,Cd:48,Sn:50,Sb:51,Te:52,I:53,Pt:78,Au:79,Hg:80,Pb:82};
const ARZ={b:5,c:6,n:7,o:8,p:15,s:16,se:34,as:33};
const BDEF=t=>t===1||t===4;
const BONDS={'-':t=>t===1,'=':t=>t===2,'#':t=>t===3,':':t=>t===4,'~':()=>true};
function ringAtoms(g){
  if(g.rg)return g.rg;
  const n=g.n,disc=new Int32Array(n).fill(-1),low=new Int32Array(n),rg=new Uint8Array(n);let T=0;
  const dfs=(u,pa)=>{
    disc[u]=low[u]=T++;
    const A=g.adj[u];
    for(let k=0;k<A.length;k++){
      const v=A[k][0];
      if(disc[v]<0){dfs(v,u);if(low[v]<low[u])low[u]=low[v];if(low[v]<=disc[u]){rg[u]=1;rg[v]=1}}
      else if(v!==pa&&disc[v]<low[u])low[u]=disc[v];
    }
  };
  for(let i=0;i<n;i++)if(disc[i]<0)dfs(i,-1);
  return g.rg=rg;
}
function qPrim(s,k){
  const c=s[k];let m;
  const num=(from)=>{let j=from;while(j<s.length&&s[j]>='0'&&s[j]<='9')j++;return[j>from?+s.slice(from,j):null,j]};
  if(c==='*')return[()=>true,1];
  if(c==='#'){const[v,j]=num(k+1);if(v==null)throw new Error('bad #');return[(g,i)=>g.z[i]===v,j-k]}
  if(c==='H'&&!(s[k+1]>='a'&&s[k+1]<='z')){const[v,j]=num(k+1),h=v==null?1:v;return[(g,i)=>g.h[i]===h,j-k]}
  if(c==='D'){const[v,j]=num(k+1),d=v==null?1:v;return[(g,i)=>g.adj[i].length===d,j-k]}
  if(c==='X'){const[v,j]=num(k+1),d=v==null?1:v;return[(g,i)=>g.adj[i].length+(g.h[i]>0?g.h[i]:0)===d,j-k]}
  if(c==='R'){const[v,j]=num(k+1);return v===0?[(g,i)=>!ringAtoms(g)[i],j-k]:[(g,i)=>!!ringAtoms(g)[i],j-k]}
  if(c==='a')return[(g,i)=>!!g.ar[i],1];
  if(c==='A')return[(g,i)=>!g.ar[i],1];
  if(c==='+'||c==='-'){
    const sg=c==='+'?1:-1;let j=k+1,v=1;
    if(s[j]>='0'&&s[j]<='9'){const r=num(j);v=r[0];j=r[1]}else{while(s[j]===c){v++;j++}}
    return[(g,i)=>g.ch[i]===sg*v,j-k];
  }
  if(c==='$')throw new Error('recursive SMARTS is not supported');
  if(c>='a'&&c<='z'){
    const two=s.substr(k,2);
    if(ARZ[two]&&two.length===2&&two!=='as'&&two!=='se'||false){}
    if(two==='se'||two==='as'){const z=ARZ[two];return[(g,i)=>g.z[i]===z&&!!g.ar[i],2]}
    if(ARZ[c]!=null){const z=ARZ[c];return[(g,i)=>g.z[i]===z&&!!g.ar[i],1]}
    throw new Error('unknown atom '+c);
  }
  if(c>='A'&&c<='Z'){
    const two=s.substr(k,2);
    if(two.length===2&&ELZ[two]!=null&&/[a-z]/.test(two[1])){const z=ELZ[two];return[(g,i)=>g.z[i]===z&&!g.ar[i],2]}
    if(ELZ[c]!=null){const z=ELZ[c];return[(g,i)=>g.z[i]===z&&!g.ar[i],1]}
  }
  throw new Error('unknown symbol '+c);
}
function qAnd(item){
  const P=[];let k=0;
  while(k<item.length){
    if(item[k]==='&'){k++;continue}
    let neg=false;if(item[k]==='!'){neg=true;k++}
    const[f,len]=qPrim(item,k);k+=len;
    P.push(neg?(g,i)=>!f(g,i):f);
  }
  if(!P.length)throw new Error('empty atom expression');
  return(g,i)=>{for(let j=0;j<P.length;j++)if(!P[j](g,i))return false;return true};
}
function qBracket(b){
  const parts=b.split(';').map(p=>p.split(',').map(qAnd));
  return(g,i)=>parts.every(or=>or.some(f=>f(g,i)));
}
function qParse(s){
  if(/[.@]/.test(s))throw new Error('unsupported syntax');
  const at=[],par=[],pb=[],ed=[],rc={},stack=[];let prev=-1,pend=null;
  const addAtom=f=>{const k=at.length;at.push(f);par.push(prev);pb.push(prev<0?null:(pend||BDEF));ed.push([]);prev=k;pend=null};
  for(let i=0;i<s.length;i++){
    const c=s[i];
    if(c==='('){stack.push(prev)}
    else if(c===')'){if(!stack.length)throw new Error('unbalanced )');prev=stack.pop()}
    else if(BONDS[c]){pend=BONDS[c]}
    else if(c>='0'&&c<='9'){
      if(prev<0)throw new Error('ring digit before atom');
      if(rc[c]){const o=rc[c];ed[prev].push([o.a,pend||o.b||BDEF]);delete rc[c]}else rc[c]={a:prev,b:pend};
      pend=null;
    }
    else if(c==='['){
      const j=s.indexOf(']',i);if(j<0)throw new Error('unclosed [');
      addAtom(qBracket(s.slice(i+1,j)));i=j;
    }
    else if(c==='*'){addAtom(()=>true)}
    else if(s.substr(i,2)==='Cl'||s.substr(i,2)==='Br'){const z=ELZ[s.substr(i,2)];addAtom((g,a)=>g.z[a]===z&&!g.ar[a]);i++}
    else if('BCNOPSFI'.includes(c)){const z=ELZ[c];addAtom((g,a)=>g.z[a]===z&&!g.ar[a])}
    else if('cnosp'.includes(c)){const z=ARZ[c];addAtom((g,a)=>g.z[a]===z&&!!g.ar[a])}
    else throw new Error('unexpected "'+c+'"');
  }
  if(stack.length)throw new Error('unbalanced (');
  if(Object.keys(rc).length)throw new Error('unclosed ring');
  if(!at.length)throw new Error('empty pattern');
  return{n:at.length,at,par,pb,ed};
}
function qMatch(g,q){
  const n=q.n,map=new Int32Array(n).fill(-1),used=new Uint8Array(g.n);
  const bt=(a,b)=>{const A=g.adj[a];for(let k=0;k<A.length;k++)if(A[k][0]===b)return A[k][1];return 0};
  const rec=k=>{
    if(k===n)return true;
    const tryA=c=>{
      if(used[c]||!q.at[k](g,c))return false;
      const E=q.ed[k];
      for(let e=0;e<E.length;e++){const t=bt(c,map[E[e][0]]);if(!t||!E[e][1](t))return false}
      map[k]=c;used[c]=1;
      if(rec(k+1))return true;
      used[c]=0;map[k]=-1;return false;
    };
    const P=q.par[k];
    if(P<0){for(let c=0;c<g.n;c++)if(tryA(c))return true;return false}
    const A=g.adj[map[P]];
    for(let m=0;m<A.length;m++)if(q.pb[k](A[m][1])&&tryA(A[m][0]))return true;
    return false;
  };
  return rec(0);
}
/* name, SMARTS-style pattern ("|" separates alternatives), set (i = assay interference, r = reactive/unwanted), an example that must match */
const ALERTS=[
['ene_rhodanine','S=C1SC(=C)C(=O)N1','i','S=C1SC(=Cc2ccccc2)C(=O)N1'],
['ene_five_het','C=C1[S,N,O]C(=[O,S,N])[N,S]C1=O','i','O=C1NC(=O)C(=Cc2ccccc2)S1'],
['catechol','[OH]c:c[OH]','i','Oc1ccccc1O'],
['hydroquinone','[OH]c1ccc([OH])cc1','i','Oc1ccc(O)cc1'],
['pyrogallol','[OH]c:c([OH]):c[OH]','i','Oc1cccc(O)c1O'],
['quinone','O=[#6]1[#6]~[#6][#6](=O)[#6]~[#6]1','i','O=C1C=CC(=O)C=C1'],
['azo_aryl','cN=Nc','i','c1ccccc1N=Nc1ccccc1'],
['aminothiophene','Nc1sccc1','i','Nc1sccc1C(=O)OC'],
['aminothiazole','Nc1nccs1','i','Nc1nccs1'],
['mannich_phenol','[OH]c:c[CH2]N','i','Oc1ccccc1CN(C)C'],
['hydroxyphenyl_hydrazone','[OH]c:c[CH]=NN','i','Oc1ccccc1C=NNc1ccccc1'],
['ene_cyano','C=C(C#N)C#N|C=C(C#N)C=O','i','N#CC(C#N)=Cc1ccccc1'],
['dienone','C=CC(=O)C=C','i','O=C(C=Cc1ccccc1)C=Cc1ccccc1'],
['8_hydroxyquinoline','[OH]c1cccc2cccnc12','i','Oc1cccc2cccnc12'],
['hydroxamic_acid','C(=O)N[OH]','i','CC(=O)NO'],
['aldehyde','[CH](=O)[#6]','r','O=Cc1ccccc1'],
['acyl_halide','C(=O)[F,Cl,Br,I]','r','CC(=O)Cl'],
['sulfonyl_halide','S(=O)(=O)[F,Cl,Br,I]','r','CS(=O)(=O)Cl'],
['isocyanate','N=C=O','r','CN=C=O'],
['isothiocyanate','N=C=S','r','CN=C=S'],
['epoxide','C1OC1','r','C1CO1'],
['aziridine','C1NC1','r','C1CN1'],
['azide','N=[N+]=[N-]','r','CN=[N+]=[N-]'],
['diazo','C=[N+]=[N-]','r','C=[N+]=[N-]'],
['peroxide','OO','r','COOC'],
['thiol','[SH]','r','CS'],
['disulfide','SS','r','CSSC'],
['michael_acceptor_terminal','[CH2]=[C]C(=O)','r','C=CC(=O)N'],
['enone_acyclic','[C;!R]=[C;!R]C(=O)[#6]','r','O=C(C=Cc1ccccc1)c1ccccc1'],
['nitro','[#6][N+](=O)[O-]|[#6]N(=O)=O','r','c1ccccc1[N+](=O)[O-]'],
['nitroso','[#6][N;+0;D2]=O','r','CN=O'],
['hydrazine','[NH2][NX3]','r','NNc1ccccc1'],
['alkyl_halide','[CX4][Cl,Br,I]','r','CCCl'],
['sulfonate_ester','S(=O)(=O)O[CX4]','r','CS(=O)(=O)OC'],
['thioester','[#6]C(=O)S[#6]','r','CC(=O)SC'],
['aldimine','[CH;!R]=[N;!R][#6]','r','C(=Nc1ccccc1)c1ccccc1'],
['anhydride','C(=O)OC(=O)','r','CC(=O)OC(C)=O'],
['aryl_ester','C(=O)Oc','r','CC(=O)Oc1ccccc1'],
['thiocarbonyl','C=S','r','CC(=S)N'],
['aromatic_amine','[NH2]c','r','Nc1ccccc1'],
['aryl_hydroxylamine','c[NX3][OH]','r','ONc1ccccc1'],
['quaternary_N','[N+;D4]','r','C[N+](C)(C)C'],
['long_alkyl_chain','[CH2;!R][CH2;!R][CH2;!R][CH2;!R][CH2;!R][CH2;!R][CH2;!R]','r','CCCCCCCCC'],
['unusual_element','[!#1;!#5;!#6;!#7;!#8;!#9;!#15;!#16;!#17;!#35;!#53]','r','C[Si](C)(C)C']
];
function qCompile(smarts){return smarts.split('|').map(x=>qParse(x.trim()))}
function qAny(g,qs){for(let i=0;i<qs.length;i++)if(qMatch(g,qs[i]))return true;return false}
/* ---------- QED (Bickerton et al. 2012), mean weights ---------- */
const QP={
mw:[2.817065973,392.5754953,290.7489764,2.419764353,49.22325677,65.37051707,104.9805561],
lp:[3.172690585,137.8624751,2.534937431,4.581497897,0.822739154,0.576295591,131.3186604],
ha:[2.948620388,160.4605972,3.615294657,4.435986202,0.290141953,1.300669958,148.7763046],
hd:[1.618662227,1010.051101,0.985094388,0.000000001,0.713820843,0.920922555,258.1632616],
ps:[1.876861559,125.2232657,62.90773554,87.83366614,12.01999824,28.51324732,104.5686167],
rb:[0.010000000,272.4121427,2.558379970,1.565547684,1.271567166,2.758063707,105.4420403],
ar:[3.217788970,957.7374108,2.274627939,0.000000001,1.317690384,0.375760881,312.3372610],
al:[0.010000000,1199.094025,-0.09002883,0.000000001,0.185904477,0.875193390,417.7253140]};
const QW={mw:.66,lp:.46,ha:.05,hd:.61,ps:.06,rb:.65,ar:.48,al:.95};
function qAds(x,p){
  const e1=1/(1+Math.exp(-(x-p[2]+p[3]/2)/p[4])),e2=1-1/(1+Math.exp(-(x-p[2]-p[3]/2)/p[5]));
  return(p[0]+p[1]*e1*e2)/p[6];
}
function qedOf(d){
  let s=0,w=0;
  for(const k in QW){const y=Math.max(qAds(d[k],QP[k]),1e-10);s+=QW[k]*Math.log(y);w+=QW[k]}
  return Math.exp(s/w);
}
/* ---------- graph-derived counts ---------- */
function cycNum(g,onlyAr){
  const p=new Int32Array(g.n);for(let i=0;i<g.n;i++)p[i]=i;
  const f=x=>{while(p[x]!==x){p[x]=p[p[x]];x=p[x]}return x};
  let V=0,E=0,C=0;const inV=new Uint8Array(g.n);
  for(let i=0;i<g.n;i++){
    if(g.z[i]<2)continue;
    for(const[j,t]of g.adj[i]){
      if(j<=i||g.z[j]<2)continue;
      if(onlyAr&&t!==4)continue;
      E++;inV[i]=inV[j]=1;const a=f(i),b=f(j);if(a!==b)p[a]=b;
    }
  }
  for(let i=0;i<g.n;i++){
    if(onlyAr?inV[i]:g.z[i]>1){V++;if(f(i)===i)C++}
  }
  return E-V+C;
}
function graphProps(g){
  let heavy=0,tot=0,C=0,sp3=0,chg=0,het=0;
  for(let i=0;i<g.n;i++){
    const z=g.z[i];if(z<2)continue;
    heavy++;tot+=1+(g.h[i]>0?g.h[i]:0);chg+=g.ch[i];
    if(z===6){C++;if(!g.ar[i]&&g.adj[i].every(a=>a[1]===1))sp3++}else het++;
  }
  return{heavy,tot,C,het,chg,fsp3:C?sp3/C:0,rings:cycNum(g,false),arom:cycNum(g,true)};
}
function ruleCounts(v,gp){
  const mw=v.mw,lp=v.logp,ps=v.tpsa,hd=v.hbd,ha=v.hba,rb=v.rot,b=x=>x?1:0;
  return{
    lip:b(mw>500)+b(lp>5)+b(hd>5)+b(ha>10),
    veb:b(rb>10)+b(ps>140),
    egan:b(ps>131.6)+b(lp>5.88),
    gho:b(mw<160||mw>480)+b(lp<-0.4||lp>5.6)+b(gp.tot<20||gp.tot>70),
    mue:b(mw<200||mw>600)+b(lp<-2||lp>5)+b(ps>150)+b(gp.rings>7)+b(gp.C<=4)+b(gp.het<=1)+b(rb>15)+b(ha>10)+b(hd>5),
    ro3:b(mw>300)+b(lp>3)+b(hd>3)+b(ha>3)+b(rb>3)+b(ps>60)
  };
}

/* ---------- drug-likeness and alerts: calculation and interface ---------- */
const DPB=ALERTS.map(a=>{try{return{name:a[0],set:a[2],qs:qCompile(a[1]),ex:a[3],ok:true}}catch(e){return{name:a[0],set:a[2],ex:a[3],ok:false,err:e.message}}});
function dpCustom(){
  const list=[],errors=[];
  ($('dpCus').value||'').split(/\r?\n/).forEach((ln,k)=>{
    const t=ln.trim();if(!t||t[0]==='#')return;
    const p=t.indexOf('=');
    if(p<1||p===t.length-1){errors.push('line '+(k+1)+': use  name = pattern');return}
    const name=t.slice(0,p).trim(),pat=t.slice(p+1).trim();
    try{list.push({name,set:'c',qs:qCompile(pat),ok:true})}catch(e){errors.push('line '+(k+1)+' ('+name+'): '+e.message)}
  });
  return{list,errors};
}
async function dpRun(){
  if(!rows.length){msg('Load compounds first.');return}
  if(dpBusy){msg('A calculation is already running.');return}
  if(!window.OCL){msg('The chemistry library did not load. Check your connection and reload the page.');return}
  const useI=$('dpInt').checked,useR=$('dpRea').checked,cus=dpCustom();
  if(cus.errors.length){msg('Custom alerts not understood. '+cus.errors[0]);return}
  dpBusy=true;const rs=rows,n=rs.length,st=performance.now();let t0=st,bad=0;
  try{
    for(let i=0;i<n;i++){
      if(rows!==rs)return;
      const r=rs[i],v=r.v;
      try{
        const g=graph(OCL.Molecule.fromSmiles(r.smi)),gp=graphProps(g),hit={i:[],r:[]};
        for(const a of DPB)if(a.ok&&qAny(g,a.qs))hit[a.set].push(a.name);
        const cu=[];for(const a of cus.list)if(qAny(g,a.qs))cu.push(a.name);
        v.fsp3=gp.fsp3;v.heavy=gp.heavy;v.rings=gp.rings;v.arom=gp.arom;v.chg=gp.chg;
        const ok=[v.mw,v.logp,v.tpsa,v.hbd,v.hba,v.rot].every(x=>x!=null);
        if(ok){
          const rc=ruleCounts(v,gp);
          v.lip=rc.lip;v.veb=rc.veb;v.egan=rc.egan;v.gho=rc.gho;v.mue=rc.mue;v.ro3=rc.ro3;
          v.qed=qedOf({mw:v.mw,lp:v.logp,ha:v.hba,hd:v.hbd,ps:v.tpsa,rb:v.rot,ar:gp.arom,al:hit.r.length});
        }
        v.aint=useI?hit.i.length:null;v.area=useR?hit.r.length:null;v.acus=cus.list.length?cu.length:null;
        r.t.Alerts=[...(useI?hit.i:[]),...(useR?hit.r:[]),...cu].join('; ');
      }catch(e){bad++}
      if(performance.now()-t0>40){msg('Calculating drug-likeness and alerts · '+(i+1).toLocaleString()+' of '+n.toLocaleString()+etaTxt(st,i+1,n));await tick();t0=performance.now()}
    }
    const want=DPN.filter(d=>d[0]==='aint'?useI:d[0]==='area'?useR:d[0]==='acus'?cus.list.length>0:true);
    addCols(want);
    if(!txt.includes('Alerts'))txt.push('Alerts');
    dpDone=true;alertSel='';dpList();rng='';refresh();
    msg(bad?'Done, but '+bad.toLocaleString()+' structures could not be analysed.':'');
    $('dpout').dataset.bad=bad;
  }finally{dpBusy=false}
}
function dpList(){
  const cnt=new Map(),qs=[];let done=0,any=0,lipOk=0;
  for(const r of rows){
    if(r.v.fsp3==null)continue;done++;
    if(r.v.lip!=null&&r.v.lip<=1)lipOk++;
    if(r.v.qed!=null)qs.push(r.v.qed);
    const a=(r.t.Alerts||'');if(a){any++;for(const k of a.split('; '))cnt.set(k,(cnt.get(k)||0)+1)}
  }
  if(!done){$('dpout').textContent='';$('alout').innerHTML='';return}
  qs.sort((x,y)=>x-y);const med=qs.length?qs[qs.length>>1]:null,p=x=>Math.round(x/done*100)+'%';
  $('dpout').textContent=done.toLocaleString()+' compounds analysed. '+any.toLocaleString()+' ('+p(any)+') have at least one alert, '+lipOk.toLocaleString()+' ('+p(lipOk)+') pass Lipinski with at most one violation'+(med!=null?', median QED '+med.toFixed(2):'')+'. Click an alert to filter the table.';
  $('alout').innerHTML=[...cnt].sort((a,b)=>b[1]-a[1]||a[0].localeCompare(b[0])).map(([k,c])=>`<button class="al" data-n="${esc(k)}">${esc(k)} <b>${c.toLocaleString()}</b></button>`).join('');
  markAlert();
}
function markAlert(){
  const b=$('bDpClr');if(!b)return;
  b.hidden=!alertSel;
  document.querySelectorAll('.al').forEach(x=>x.classList.toggle('on',x.dataset.n===alertSel));
}
function dpCheck(){
  if(!window.OCL){msg('The chemistry library did not load.');return}
  const fails=[];let n=0;
  for(const a of DPB){
    if(!a.ok){fails.push(a.name+' (pattern error: '+a.err+')');continue}
    n++;
    try{if(!qAny(graph(OCL.Molecule.fromSmiles(a.ex)),a.qs))fails.push(a.name+' did not match its example '+a.ex)}catch(e){fails.push(a.name+' (could not test: '+e.message+')')}
  }
  $('dpout').textContent=fails.length?'Pattern check: '+fails.length+' of '+DPB.length+' failed. '+fails.join('; ')+'.':'Pattern check passed: all '+n+' built-in alerts match their example structures.';
}
$('bDp').onclick=dpRun;
$('bDpTest').onclick=dpCheck;
$('bDpClr').onclick=()=>{alertSel='';refresh()};
$('alout').addEventListener('click',e=>{const b=e.target.closest('.al');if(!b)return;alertSel=alertSel===b.dataset.n?'':b.dataset.n;refresh()});

draw();
