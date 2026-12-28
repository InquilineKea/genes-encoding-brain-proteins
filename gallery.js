'use strict';
const $=id=>document.getElementById(id), esc=x=>String(x??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const AA={ALA:'A',ARG:'R',ASN:'N',ASP:'D',CYS:'C',GLN:'Q',GLU:'E',GLY:'G',HIS:'H',ILE:'I',LEU:'L',LYS:'K',MET:'M',PHE:'F',PRO:'P',SER:'S',THR:'T',TRP:'W',TYR:'Y',VAL:'V',SEC:'U',PYL:'O'};
const qcolor=q=>q>90?'#2859c5':q>=70?'#5fc5e6':q>=50?'#ffd44f':'#f08b3e';
const pcolor=t=>'hsl('+Math.round(240*(1-t))+',70%,57%)';
let G,F,states=[],cache=new Map(),mobileCPU=new URLSearchParams(location.search).get('cpu')==='1';
const mean=x=>x.length?x.reduce((a,b)=>a+b,0)/x.length:NaN;
const f=(x,n=1)=>Number.isFinite(x)?x.toFixed(n):'—';
const href=(path,g)=>path+'?gene='+encodeURIComponent(g);
function parse(pdb){
 const ca=[],atoms=[],seen=new Set;
 for(const l of pdb.split(/\r?\n/)){
  if(!l.startsWith('ATOM  ')||![' ','A'].includes(l[16]))continue;
  const r=+l.slice(22,26),x=+l.slice(30,38),y=+l.slice(38,46),z=+l.slice(46,54),q=+l.slice(60,66),chain=l[21],res=l.slice(17,20),atom=l.slice(12,16).trim();
  if(![r,x,y,z,q].every(Number.isFinite))continue;
  atoms.push({r,x,y,z,q,chain,res,atom});
  const key=chain+':'+r+':'+l[26];if(atom==='CA'&&!seen.has(key)){seen.add(key);ca.push({r,x,y,z,q,chain,res,aa:AA[res]||'X',ins:l[26]})}
 }
 return {ca,atomCount:atoms.length};
}
async function fetchModel(acc,seq){
 if(!cache.has(acc))cache.set(acc,(async()=>{
  let res=await fetch('https://alphafold.ebi.ac.uk/api/prediction/'+encodeURIComponent(acc),{signal:AbortSignal.timeout(16000)});
  if(!res.ok)throw Error('AlphaFold model index unavailable (HTTP '+res.status+')');
  const list=await res.json(),found=list.filter(x=>x.uniprotAccession===acc&&x.pdbUrl);
  const m=found.find(x=>x.uniprotStart===1&&x.uniprotEnd===seq?.length)||found[0];
  if(!m)throw Error('No exact-accession AlphaFold model was returned.');
  res=await fetch(m.pdbUrl,{signal:AbortSignal.timeout(25000)});if(!res.ok)throw Error('Coordinate download unavailable (HTTP '+res.status+')');
  let pdb=await res.text(),{ca,atomCount}=parse(pdb);if(ca.length<3)throw Error('Coordinate file has no usable Cα trace.');
  // AlphaFold DB normally numbers residues in UniProt coordinates. Verify positional sequence identity before mapping annotation.
  const exact=!!(seq&&ca.every(c=>c.r>=1&&c.r<=seq.length&&seq[c.r-1]===c.aa&&c.ins===' ')&&new Set(ca.map(c=>c.r)).size===ca.length&&ca.every(c=>c.chain===ca[0].chain));
  return {meta:m,pdb,ca,atomCount,exact};
 })().catch(e=>{cache.delete(acc);throw e}));
 return cache.get(acc);
}
function template(i){return '<article class="panel viewer-panel" id="panel'+i+'"><div class="viewer-head"><h2 id="h'+i+'">Protein '+(i+1)+'</h2><span id="tier'+i+'" class="tag"></span></div><form class="gene-form" id="form'+i+'"><input id="gene'+i+'" list="gallery-genes" aria-label="Gene symbol '+(i+1)+'" placeholder="Enter gene symbol"><button type="submit">Load protein</button></form><div id="meta'+i+'" class="model-meta"></div><div class="controls"><div><label for="color'+i+'">Color</label><select id="color'+i+'"><option value="plddt">AlphaFold confidence</option><option value="sequence">Sequence position</option></select></div><div><label for="rep'+i+'">Representation</label><select id="rep'+i+'"><option value="ribbon">Ribbon + selected atoms</option><option value="stick">Atomic sticks</option><option value="sphere">Space-filling atoms</option></select></div><div><label for="rend'+i+'">Renderer</label><select id="rend'+i+'"><option value="auto">WebGL if available</option><option value="cpu">Cα trace (CPU)</option></select></div><button id="reset'+i+'" type="button">Reset view</button><button id="zoom'+i+'" type="button">Fit selection</button></div><div class="stage" id="stage'+i+'"><div id="gl'+i+'" class="mol3d"></div><canvas id="cpu'+i+'" class="fallback" hidden aria-label="Interactive projected backbone trace"></canvas><div id="msg'+i+'" class="overlay">Loading atlas…</div></div><div id="notice'+i+'" class="stage-note"></div><div id="stats'+i+'" class="metricgrid"></div><div id="links'+i+'" class="links"></div><h3 style="font-size:.85rem;margin-bottom:.2rem">Confidence by residue &amp; sequence features</h3><canvas id="track'+i+'" class="confidence-track" aria-label="Residue-confidence track. Click to inspect a residue."></canvas><div id="res'+i+'" class="res-info">Choose a gene to inspect its residues.</div><details open><summary>Verified UniProt features</summary><div id="features'+i+'" class="feature-list"></div><p class="feature-note" id="featureNote'+i+'"></p></details></article>'}
function init(i){
 const s={i,token:0,gene:null,model:null,features:[],selection:null,viewer:null,mode:'cpu',rotX:.42,rotY:.68,zoom:1,drag:null,projected:[]};states[i]=s;
 $('rend'+i).value=mobileCPU?'cpu':'auto';
 $('form'+i).addEventListener('submit',e=>{e.preventDefault();load(s,$('gene'+i).value)});
 $('color'+i).onchange=$('rep'+i).onchange=()=>style(s);
 $('rend'+i).onchange=()=>s.model&&render(s);
 $('reset'+i).onclick=()=>{s.rotX=.42;s.rotY=.68;s.zoom=1;if(s.mode==='webgl'&&s.viewer){s.viewer.zoomTo();s.viewer.render()}else drawCPU(s)};
 $('zoom'+i).onclick=()=>fitSelection(s);
 let c=$('cpu'+i);
 c.addEventListener('pointerdown',e=>{c.setPointerCapture(e.pointerId);s.drag={x:e.clientX,y:e.clientY,moved:false}});
 c.addEventListener('pointermove',e=>{if(!s.drag)return;let dx=e.clientX-s.drag.x,dy=e.clientY-s.drag.y;s.rotY+=dx*.009;s.rotX+=dy*.009;s.drag.x=e.clientX;s.drag.y=e.clientY;if(Math.abs(dx)+Math.abs(dy)>2)s.drag.moved=true;drawCPU(s)});
 c.addEventListener('pointerup',e=>{if(s.drag&&!s.drag.moved){let r=c.getBoundingClientRect(),x=e.clientX-r.left,y=e.clientY-r.top,best=null,d=144;for(let p of s.projected){let v=(p.x-x)**2+(p.y-y)**2;if(v<d){d=v;best=p.c}}if(best)selectResidue(s,best.r)}s.drag=null});
 c.addEventListener('wheel',e=>{e.preventDefault();s.zoom=Math.max(.35,Math.min(8,s.zoom*Math.exp(-e.deltaY*.001)));drawCPU(s)},{passive:false});
 $('track'+i).onclick=e=>{if(!s.model)return;let r=e.currentTarget.getBoundingClientRect(),ca=s.model.ca,n=s.model.meta.uniprotEnd||ca[ca.length-1].r,ix=Math.max(1,Math.min(n,Math.round((e.clientX-r.left)/r.width*n)));let p=ca.reduce((a,c)=>Math.abs(c.r-ix)<Math.abs(a.r-ix)?c:a,ca[0]);selectResidue(s,p.r)};
 new ResizeObserver(()=>{if(s.mode==='webgl'&&s.viewer){try{s.viewer.resize();s.viewer.render()}catch(e){fallback(s,'WebGL resize failed')}}else drawCPU(s);drawTrack(s)}).observe($('stage'+i));
}
function setURL(){if(states.some(s=>!s.gene))return;let u=new URL(location.href);u.searchParams.set('gene',states[0].gene);u.searchParams.set('compare',states[1].gene);history.replaceState(null,'',u)}
function fail(s,msg){let i=s.i;$('msg'+i).hidden=false;$('msg'+i).innerHTML='<span class="error">'+esc(msg)+'</span>';$('notice'+i).textContent='No model displayed. Use the source links to verify availability.'}
async function load(s,query){
 const i=s.i,key=Object.keys(G).find(g=>g.toUpperCase()===String(query).trim().toUpperCase());if(!key){fail(s,'Unknown atlas gene. Choose a symbol from the search list.');return}
 const t=++s.token,spec=G[key],acc=spec.accession,rec=F[acc];s.gene=key;s.model=null;s.features=[];s.selection=null;s.rotX=.42;s.rotY=.68;s.zoom=1;$('gene'+i).value=key;$('h'+i).textContent=key;$('tier'+i).textContent=spec.tier||'Atlas record';$('meta'+i).textContent=[spec.name,acc].filter(Boolean).join(' · ');$('notice'+i).textContent='';$('msg'+i).hidden=false;$('msg'+i).textContent='Retrieving actual AlphaFold DB coordinates…';$('features'+i).innerHTML='';$('stats'+i).innerHTML='';$('res'+i).textContent='Waiting for model.';$('featureNote'+i).textContent='';$('links'+i).innerHTML='<a href="'+href('mechanism.html',key)+'">Evidence chain</a><a href="'+href('protein-workbench.html',key)+'">Protein chemistry</a><a href="'+href('complexes.html',key)+'">Multiprotein assemblies</a>'+(acc?'<a target="_blank" rel="noopener" href="https://www.uniprot.org/uniprotkb/'+encodeURIComponent(acc)+'/entry">UniProt '+esc(acc)+'</a><a target="_blank" rel="noopener" href="https://alphafold.ebi.ac.uk/entry/'+encodeURIComponent(acc)+'">AlphaFold DB</a>':'');
 if(s.viewer){s.viewer.removeAllModels();s.viewer.render()}
 drawCPU(s);drawTrack(s);setURL();compare();
 if(!acc){fail(s,'No reviewed protein accession has been mapped for this gene.');return}
 try{let m=await fetchModel(acc,rec?.sequence);if(t!==s.token)return;s.model=m;s.features=m.exact&&rec?rec.features.filter(x=>Number.isFinite(x.start)&&Number.isFinite(x.end)&&m.ca.some(c=>c.r>=x.start&&c.r<=x.end)):[];
   $('links'+i).innerHTML+='<a target="_blank" rel="noopener" href="'+esc(m.meta.pdbUrl)+'">Actual PDB coordinates</a>';
   $('stats'+i).innerHTML=[['Modeled residues',m.ca.length],['Mean pLDDT',f(mean(m.ca.map(c=>c.q)))],['Atoms in model',m.atomCount.toLocaleString()]].map(a=>'<div class="metric"><b>'+esc(a[1])+'</b><span>'+esc(a[0])+'</span></div>').join('');
   $('features'+i).innerHTML=s.features.map((x,j)=>'<button type="button" data-feature="'+j+'"><b>'+esc(x.type)+'</b> '+esc(x.description||'')+' · '+x.start+'–'+x.end+'</button>').join('');
   $('features'+i).querySelectorAll('button').forEach(b=>b.onclick=()=>{let x=s.features[+b.dataset.feature];s.selection={start:x.start,end:x.end,name:x.type+' '+x.description};highlight(s);resInfo(s)});
   $('featureNote'+i).textContent=m.exact?(s.features.length?'Position mapping verified from model Cα residue letters against the reviewed UniProt sequence. Select a feature to highlight its modeled range.':'Position mapping verified; no feature intervals available in atlas extract.'):'Model sequence/numbering not exactly verified against atlas sequence. Feature overlay withheld; model coordinates still shown.';
   $('res'+i).textContent='Click the model or the confidence track to inspect an actual modeled residue.';
   $('msg'+i).hidden=true;render(s);drawTrack(s);compare();
 }catch(e){if(t===s.token)fail(s,e.message)}
}
function render(s){
 let i=s.i;if($('rend'+i).value==='cpu')return fallback(s,'CPU mode selected');
 try{
  if(!window.$3Dmol)throw Error('WebGL library unavailable');
  $('gl'+i).hidden=false;$('cpu'+i).hidden=true;
  if(!s.viewer)s.viewer=$3Dmol.createViewer($('gl'+i),{backgroundColor:'#071523',antialias:true});
  if(!s.viewer)throw Error('WebGL context unavailable');
  s.viewer.removeAllModels();s.viewer.addModel(s.model.pdb,'pdb',{keepH:false});s.mode='webgl';style(s);s.viewer.zoomTo();s.viewer.render();s.viewer.setClickable({},true,atom=>selectResidue(s,atom.resi));
  $('notice'+i).innerHTML='<strong>WebGL ribbon / atom viewer</strong> · drag to rotate; scroll or pinch to zoom. '+esc(s.model.meta.entryId||'AlphaFold model')+'.';
 }catch(e){fallback(s,e.message)}
}
function fallback(s,reason){
 s.mode='cpu';$('gl'+s.i).hidden=true;$('cpu'+s.i).hidden=false;
 $('notice'+s.i).innerHTML='<strong>Cα trace fallback</strong> · '+esc(reason||'')+'. Drag to rotate; scroll to zoom. Ribbon/atom modes require WebGL; trace geometry is actual alpha-carbon coordinates.';
 drawCPU(s);
}
function selecion(s){if(!s.selection)return null;return {resi:s.model.ca.filter(c=>c.r>=s.selection.start&&c.r<=s.selection.end).map(c=>c.r)}}
function style(s){
 if(!s.model)return;if(s.mode!=='webgl'||!s.viewer){drawCPU(s);return}
 try{
  const v=s.viewer,i=s.i,rep=$('rep'+i).value,col=$('color'+i).value,cf=a=>col==='plddt'?qcolor(a.b):pcolor(Math.max(0,Math.min(1,(a.resi-1)/((s.model.meta.uniprotEnd||s.model.ca.length)-1||1))));
  const sel=selecion(s);v.removeAllLabels();v.setStyle({}, {});
  if(rep==='ribbon'){v.setStyle({},{cartoon:{colorfunc:cf}});if(sel)v.addStyle(sel,{stick:{radius:.13,colorscheme:'Jmol'},cartoon:{color:'#d8f7a5'}})}
  else if((rep==='stick'||rep==='sphere')&&s.model.atomCount>27000&&!sel){v.setStyle({},{cartoon:{colorfunc:cf}});$('notice'+i).textContent='Large model: select a feature or residue before showing all selected atoms (performance guard).'}
  else {if(sel)v.setStyle({},{cartoon:{color:'#425e72',opacity:.6}});let spec=rep==='stick'?{stick:{radius:.14,colorfunc:cf}}:{sphere:{scale:.55,colorfunc:cf}};v.addStyle(sel||{},spec)}
  if(s.selection&&s.selection.start===s.selection.end){const p=s.model.ca.find(c=>c.r===s.selection.start);if(p)v.addLabel(p.res+' '+p.r,{position:{x:p.x,y:p.y,z:p.z},fontSize:12,backgroundColor:'#132e40',fontColor:'white',backgroundOpacity:.8})}
  v.render();
 }catch(e){fallback(s,'WebGL style failed: '+e.message)}
}
function highlight(s){style(s);drawTrack(s);for(let b of $('features'+s.i).querySelectorAll('button')){let x=s.features[+b.dataset.feature];b.classList.toggle('active',x.start===s.selection?.start&&x.end===s.selection?.end)}}
function selectResidue(s,r){r=+r;if(!s.model?.ca.some(c=>c.r===r))return;s.selection={start:r,end:r,name:'Residue '+r};highlight(s);resInfo(s)}
function resInfo(s){let p=s.model.ca.filter(c=>c.r>=s.selection.start&&c.r<=s.selection.end);let text=p.length===1?p[0].res+' '+p[0].r+' · pLDDT '+f(p[0].q)+' · Cα ('+p[0].x.toFixed(2)+', '+p[0].y.toFixed(2)+', '+p[0].z.toFixed(2)+') Å':s.selection.name+' '+s.selection.start+'–'+s.selection.end+' · '+p.length+' modeled residues · mean pLDDT '+f(mean(p.map(x=>x.q)));
 $('res'+s.i).textContent=text}
function fitSelection(s){if(!s.model)return;if(s.mode==='webgl'){s.viewer.zoomTo(selecion(s)||{});s.viewer.render()}else {s.zoom=s.selection?2.2:1;drawCPU(s)}}
function drawCPU(s){
 const c=$('cpu'+s.i),r=c.getBoundingClientRect(),w=r.width,h=r.height;if(!w||!h)return;const dpr=Math.min(devicePixelRatio||1,2);c.width=Math.round(w*dpr);c.height=Math.round(h*dpr);let ctx=c.getContext('2d');ctx.scale(dpr,dpr);ctx.clearRect(0,0,w,h);s.projected=[];if(!s.model)return;
 const ca=s.model.ca,focus=s.selection&&s.zoom>1.2?ca.filter(c=>c.r>=s.selection.start&&c.r<=s.selection.end):ca,b=focus.length?focus:ca,cx=mean(b.map(c=>c.x)),cy=mean(b.map(c=>c.y)),cz=mean(b.map(c=>c.z)),rad=Math.max(...ca.map(p=>Math.hypot(p.x-cx,p.y-cy,p.z-cz)),1),sc=Math.min(w,h)*.43/rad*s.zoom,co=Math.cos(s.rotY),si=Math.sin(s.rotY),cxr=Math.cos(s.rotX),sxr=Math.sin(s.rotX);
 const ps=ca.map(c=>{let x=c.x-cx,y=c.y-cy,z=c.z-cz,xx=co*x+si*z,zz=-si*x+co*z,yy=cxr*y-sxr*zz,zzz=sxr*y+cxr*zz;return {x:w/2+xx*sc,y:h/2-yy*sc,z:zzz,c}});
 const sel=p=>s.selection&&p.c.r>=s.selection.start&&p.c.r<=s.selection.end;
 const edges=ps.slice(1).map((p,j)=>[ps[j],p]).filter(([a,b])=>a.c.chain===b.c.chain&&b.c.r===a.c.r+1&&Math.hypot(a.c.x-b.c.x,a.c.y-b.c.y,a.c.z-b.c.z)<5.5).sort((a,b)=>(a[0].z+a[1].z)-(b[0].z+b[1].z));
 const color=p=>$('color'+s.i).value==='plddt'?qcolor(p.c.q):pcolor(p.c.r/(s.model.meta.uniprotEnd||ca.length));
 ctx.lineCap='round';for(let [a,b] of edges){ctx.beginPath();ctx.moveTo(a.x,a.y);ctx.lineTo(b.x,b.y);ctx.strokeStyle=sel(a)&&sel(b)?'#d8f7a5':color(b);ctx.globalAlpha=s.selection&&!sel(a)&&!sel(b)?.55:.95;ctx.lineWidth=sel(a)&&sel(b)?3:1.7;ctx.stroke()}
 ctx.globalAlpha=1;for(let p of ps.filter(sel)){if(s.selection.start===s.selection.end){ctx.beginPath();ctx.fillStyle='#d8f7a5';ctx.arc(p.x,p.y,5,0,2*Math.PI);ctx.fill()}}
 s.projected=ps;
}
function drawTrack(s){
 const c=$('track'+s.i),w=c.clientWidth,h=c.clientHeight;if(!w||!h)return;const dpr=Math.min(devicePixelRatio||1,2);c.width=w*dpr;c.height=h*dpr;let ctx=c.getContext('2d');ctx.scale(dpr,dpr);ctx.clearRect(0,0,w,h);if(!s.model)return;
 const ca=s.model.ca,n=s.model.meta.uniprotEnd||ca[ca.length-1].r;
 for(let p of ca){const x=(p.r-1)*w/n;ctx.fillStyle=qcolor(p.q);ctx.fillRect(x,40-p.q*.35,Math.max(1,w/n),p.q*.35)}
 s.features.forEach((x,j)=>{ctx.fillStyle=['#55a3b9','#c3aeef','#66c7a1','#dcaf7f'][j%4];ctx.fillRect((x.start-1)*w/n,45+j%3*6,Math.max(1,(x.end-x.start+1)*w/n),5)});
 if(s.selection){ctx.strokeStyle='#d8f7a5';ctx.lineWidth=2;ctx.strokeRect((s.selection.start-1)*w/n,1,Math.max(2,(s.selection.end-s.selection.start+1)*w/n),63)}
 ctx.font='10px system-ui';ctx.fillStyle='#afc6d0';ctx.fillText('1',4,72);ctx.fillText(String(n),Math.max(0,w-30),72);
}
function compare(){
 $('comparison').innerHTML='<div class="compare-grid">'+states.map(s=>{if(!s.gene)return '<div class="compare-card">Choose protein</div>';let r=G[s.gene],m=r.mechanism||{},v=s.model,feature=F[r.accession],text=m.neural||m.protein||'Detailed mechanism evidence is available for selected atlas candidates.';return '<div class="compare-card"><strong>'+esc(s.gene)+'</strong><div>'+esc(r.name||'')+' · '+esc(r.accession||'unmapped')+'</div><p>'+esc(text)+'</p>'+(feature?.sequence?'<div>Reviewed sequence length: '+feature.sequence.length+' aa</div>':'')+(v?'<div>Model: '+v.ca.length+' residues · '+f(mean(v.ca.map(c=>c.q)))+' mean pLDDT</div>':'')+'<p><a href="'+href('mechanism.html',s.gene)+'">Inspect evidence and caveats →</a></p></div>'}).join('')+'</div>'
}
(async()=>{
 $('viewers').innerHTML=template(0)+template(1);init(0);init(1);
 try{let [d,f]=await Promise.all([fetch('mechanism-data.json').then(r=>r.json()),fetch('protein-sequence-features.json').then(r=>r.json())]);G=d.genes;F=f.accessions;
 $('gallery-genes').innerHTML=Object.keys(G).map(g=>'<option value="'+esc(g)+'">').join('');
 document.querySelectorAll('[data-a]').forEach(b=>b.onclick=()=>{load(states[0],b.dataset.a);load(states[1],b.dataset.b)});
 let p=new URLSearchParams(location.search);load(states[0],p.get('gene')||'KDM5B');load(states[1],p.get('compare')||'KCNMA1');
 }catch(e){states.forEach(s=>fail(s,'Atlas data unavailable: '+e.message))}
})();
window.__gallery={states,parse,selectResidue};
