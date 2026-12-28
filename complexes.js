'use strict';
const C=ComplexCore,$=id=>document.getElementById(id),E=x=>String(x??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c])),fmt=x=>C.finite(x)?Number(x.toFixed(2)).toLocaleString():'—';
const colors=['#7be3d3','#ecb478','#a89ff7','#eb91bf','#99c85e','#80b9ef','#ebd86e','#d78ce8','#80d6a6','#e58a83','#a6bcff','#e3abce'];
let D,S,P,M,selected='CACNA1A',cpSelected='CPX-285',cpPage=0,rankPage=0,rankFiltered=[],cpFiltered=[],atlasIds=[],rowsById,structById,modelToken=0,currentStruct=null,viewer=null,model=null,trace=[],sourceChainMap=new Map(),focusEntity=null,ax=.43,ay=.6,zscale=1,drag=null,mode='cpu',cifText=null,frameId=null;
const color=i=>colors[(i||0)%colors.length];
const evidence=z=>z.physical?'Physical interaction evidence':z.mixedSpecies?'Mixed-species experimental reconstruction':'Curated reconstruction / inferred';
const badge=z=>'<span class="source-pill '+(z.physical?'':'inferred')+'">'+E(evidence(z))+'</span>';
const href=(file,g)=>file+'.html?gene='+encodeURIComponent(g);
function init(){
 rowsById=new Map(D.complexes.map(z=>[z.id,z]));structById=new Map(P.structures.map(z=>[z.id,z]));atlasIds=[...new Set(Object.values(S.genes).flatMap(z=>z.ids))];
 let url=new URLSearchParams(location.search),q=url.get('gene');if(S.genes[q])selected=q;let cpx=url.get('complex');if(rowsById.has(cpx))cpSelected=cpx;
 $('geneList').innerHTML=Object.entries(M.genes).map(([g,z])=>'<option value="'+E(g)+'">'+E(z.name)+'</option>').join('');
 $('genePresets').innerHTML=['KDM5B','CACNA1A','KCNMA1','GRM3','NSF','GRIN2B','GABRA2','TNRC6B'].map(g=>'<button data-g="'+g+'">'+g+'</button>').join('');
 $('genePresets').querySelectorAll('button').forEach(b=>b.onclick=()=>chooseGene(b.dataset.g));$('chooseGene').onclick=()=>chooseGene($('gene').value);$('gene').onkeydown=e=>{if(e.key==='Enter')chooseGene(e.target.value)};
 $('structSelect').innerHTML=P.structures.map(r=>'<option value="'+r.id+'">'+E(r.id+' · '+r.title.slice(0,100))+'</option>').join('');
 $('complexType').innerHTML+=Object.keys(D.meta.counts.types).sort().map(k=>'<option>'+E(k)+'</option>').join('');
 $('loadModel').onclick=()=>loadModel($('structSelect').value);$('structSelect').onchange=()=>loadModel($('structSelect').value);
 $('representation').onchange=()=>{if(cifText)renderModel()};$('resetView').onclick=()=>{ax=.43;ay=.6;zscale=1;if(viewer){viewer.zoomTo();viewer.render()}drawCPU()};$('spin').onchange=()=>{if(viewer&&mode==='webgl')viewer.spin($('spin').checked?'y':false);animateCPU()};
 for(let id of ['complexEvidence','complexType','complexScope','complexSort'])$(id).onchange=()=>{cpPage=0;drawCatalog()};$('complexSearch').oninput=()=>{cpPage=0;drawCatalog()};
 for(let id of ['rankMeasure','tierScope','hasComplex'])$(id).onchange=()=>{rankPage=0;drawRanks()};$('rankSearch').oninput=()=>{rankPage=0;drawRanks()};
 $('complexPrev').onclick=()=>{cpPage--;drawCatalog()};$('complexNext').onclick=()=>{cpPage++;drawCatalog()};$('rankPrev').onclick=()=>{rankPage--;drawRanks()};$('rankNext').onclick=()=>{rankPage++;drawRanks()};
 $('exportRanks').onclick=()=>{let blob=new Blob([C.csv(rankFiltered)],{type:'text/csv;charset=utf-8'}),u=URL.createObjectURL(blob),a=document.createElement('a');a.href=u;a.download='protein-complexity.csv';a.click();setTimeout(()=>URL.revokeObjectURL(u),1000)};
 const c=D.meta.counts;
 $('head').innerHTML=[['Curated human complexes',c.sourceComplexes],['Physical evidence',c.physical],['Known protein copy counts',c.knownCopies],['Atlas complex-linked genes',c.atlasMapped],['Atlas subunit annotations',c.atlasSubunitText],['Experimental assembly models',P.structures.length]].map(([k,v])=>'<div><strong>'+v.toLocaleString()+'</strong><span>'+E(k)+'</span></div>').join('');
 $('typeStats').innerHTML=Object.entries(c.types).sort((a,b)=>b[1]-a[1]).map(([k,v])=>'<div><strong>'+v+'</strong><span>'+E(k)+'</span></div>').join('');
 $('methodCounts').innerHTML='<p>Curated release '+E(D.meta.release)+' · '+c.atlasRelevantComplexes+' records include an atlas accession. '+c.atlasPhysical+' atlas genes have at least one physically supported record. Standard reference coverage: '+c.backgroundCovered.toLocaleString()+' / '+c.backgroundTotal.toLocaleString()+' non-atlas reviewed human proteins with any curated membership. Percentiles among annotated background only, not all genes.</p>';
 chooseGene(selected);drawCatalog();drawRanks();chooseComplex(cpSelected);
 let first=url.get('pdb')||S.genes[selected].structures[0]?.id||'8X90';if(!structById.has(first))first='8X90';$('structSelect').value=first;loadModel(first);
}
function chooseGene(query){
 const s=Object.keys(S.genes).find(g=>g.toLowerCase()===String(query).trim().toLowerCase()||S.genes[g].accession===query);
 if(!s){$('gene').setCustomValidity('Choose a valid atlas gene or exact reviewed accession.');$('gene').reportValidity();$('gene').setCustomValidity('');return}
 selected=s;$('gene').value=s;history.replaceState(null,'','?gene='+encodeURIComponent(s)+location.hash);drawGene();if($('complexScope').value==='gene'){cpPage=0;drawCatalog()}
}
function drawGene(){
 let z=S.genes[selected],d=M.genes[selected],a=z.percentiles;
 let boxes=[['Curated record count',z.complexCount],['Physical-record count',z.physicalCount],['Largest known protein copies',z.maxKnownCopies],['Largest distinct protein types',z.maxDistinct],['Largest protein-only mass (kDa)',z.maxKnownMassKda],['Annotated domains',z.domainCount],['Largest exact-mapped deposited protein chains',z.maxPdbProteinChains],['Distinct curated co-members',z.coMembers],['Physical co-members',z.physicalCoMembers]];
 $('geneProfile').innerHTML='<h3>'+E(selected)+' · '+E(d.name)+'</h3><p class="quiet">'+E(z.accession||'No reviewed protein accession')+' · '+E(d.tier)+' cognitive evidence tier · <a href="'+href('mechanism',selected)+'">Mechanistic evidence ↗</a> · <a href="'+href('gallery',selected)+'">Monomer gallery ↗</a></p><div class="complex-cards">'+boxes.map(([k,v])=>'<div class="complex-card"><strong>'+fmt(v)+'</strong><small>'+E(k)+'</small></div>').join('')+'</div>'+(z.complexCount===null?'<div class="source-warning">No matched record in the current human curated complex catalog. This is a coverage gap, not evidence that the protein acts alone. Review the separate subunit and structure sources below.</div>':'<p class="quiet small">Parent-accession matches: '+z.complexCount+'; exact source protein identifier matches: '+z.matchedExactCount+'. Breadth percentile among non-atlas proteins with curated membership: '+fmt(a.complexCount)+'.</p>')+'<div class="inner"><h3>Reviewed UniProt subunit and interaction annotation</h3><p>'+E(z.sourceSubunit||'No retrieved subunit-structure annotation.')+'</p>'+(z.accession?'<a href="https://www.uniprot.org/uniprotkb/'+E(z.accession)+'/entry#interaction">Source entry ↗</a>':'')+'<p class="quiet small">Protein interaction text may include transient partners, by-similarity claims, processing and assembly states. It is not added to the curated stoichiometry count.</p></div>';
 $('genePdb').innerHTML='<h3>Representative experimentally determined assemblies</h3>'+(z.structures.length?'<div class="complex-cards">'+z.structures.map(x=>{let r=structById.get(x.id);return '<div class="complex-card"><strong>'+E(x.id)+'</strong><p class="small">'+E(r.title)+'</p><small>'+r.proteinCount+' deposited protein chains, '+r.proteinEntities+' protein entities · '+(x.exactAccession?'Exact parent accession mapped':'Selected homolog/construct example')+'</small><button data-structure="'+r.id+'">Explore assembly</button></div>'}).join('')+'</div>':'<p class="quiet">No representative experimental structure selected for this gene in this release. The monomer prediction viewer remains available separately.</p>');
 $('genePdb').querySelectorAll('button').forEach(b=>b.onclick=()=>selectStructure(b.dataset.structure));
 $('geneCPX').innerHTML='<h3>Matching curated complex records</h3>'+(z.ids.length?'<div class="compact-list">'+z.ids.map(id=>rowsById.get(id)).filter(Boolean).map(c=>'<button data-cpx="'+c.id+'">'+E(c.name)+' · '+E(c.type)+' · '+(c.physical?'physical':'reconstruction')+'</button>').join('')+'</div>':'<p class="quiet">No curated complex match for this accession.</p>');
 $('geneCPX').querySelectorAll('button').forEach(b=>b.onclick=()=>{chooseComplex(b.dataset.cpx);$('complexDetail').scrollIntoView({behavior:'smooth',block:'start'})});
}
function selectStructure(id){$('structSelect').value=id;loadModel(id);$('structureMeta').scrollIntoView({behavior:'smooth',block:'center'})}
function showStructureMeta(r){
 if(!r)return;
 $('structureMeta').innerHTML='<h3>'+E(r.id)+' · '+E(r.title)+'</h3><div class="complex-cards">'+[['Deposited protein chains',r.proteinCount],['Distinct protein entities',r.proteinEntities],['Modeled polymer copies',r.polymerCount],['Resolution Å',r.resolution?.[0]],['Assembly mass kDa',r.weightKda],['Protein interface entities',r.interfaceCount]].map(([k,v])=>'<div class="complex-card"><strong>'+fmt(v)+'</strong><small>'+E(k)+'</small></div>').join('')+'</div><div class="source-warning">'+E(r.context)+'</div><p class="quiet small">'+E(r.method)+' · '+E(r.assemblyDetails.details)+' · '+E(r.stoichiometry?.join(' ')||'symmetry stoichiometry unavailable')+' · <a href="https://www.rcsb.org/structure/'+r.id+'">RCSB entry ↗</a> · <a href="https://files.rcsb.org/download/'+r.id+'-assembly1.cif">Download actual assembly coordinates ↗</a></p>';
 $('entityLegend').innerHTML='<h3>Deposited polymer entities</h3>'+r.entities.map((e,i)=>'<button data-entity="'+E(e.id)+'"><i class="swatch" style="background:'+color(i)+'"></i><b>'+E(e.name)+'</b> · '+(e.instances??'unknown')+' '+E(e.type)+'<small>Accession: '+E(e.uniprot.map(x=>x.accession).join(', ')||'not mapped')+' · '+E([...new Set(e.sourceOrganisms.map(x=>x.name))].join(', ')||'source not listed')+'<br>Source author chains: '+E(e.authorChains.join(', '))+'</small></button>').join('');
 $('entityLegend').querySelectorAll('button').forEach(b=>b.onclick=()=>{focusEntity=focusEntity===b.dataset.entity?null:b.dataset.entity;$('entityLegend').querySelectorAll('button').forEach(x=>x.classList.toggle('active',x.dataset.entity===focusEntity));if(cifText)applyStyle();else drawCPU()});
}
async function loadModel(id){
 let r=structById.get(id);if(!r)return;let token=++modelToken;currentStruct=r;focusEntity=null;sourceChainMap=new Map();trace=[];cifText=null;model=null;showStructureMeta(r);$('modelStatus').textContent='Retrieving deposited biological assembly coordinates…';if(viewer){viewer.clear();viewer.render()}drawCPU();
 try{
  let res=await fetch('https://files.rcsb.org/download/'+id+'-assembly1.cif',{signal:AbortSignal.timeout(30000)});if(!res.ok)throw Error('HTTP '+res.status);let text=await res.text();if(token!==modelToken)return;cifText=text;trace=C.parseCifTrace(text);
  if(!trace.length)throw Error('No backbone atoms parsed from the archived assembly');
  const cx=trace.reduce((a,p)=>a+p.x,0)/trace.length,cy=trace.reduce((a,p)=>a+p.y,0)/trace.length,cz=trace.reduce((a,p)=>a+p.z,0)/trace.length;trace=trace.map(p=>({...p,ox:p.x,oy:p.y,oz:p.z,x:p.x-cx,y:p.y-cy,z:p.z-cz}));
  ax=.43;ay=.6;zscale=1;renderModel();
 }catch(e){if(token===modelToken){$('modelStatus').textContent='Actual coordinate loading failed: '+e.message+'. Open archive entry for coordinates.';drawCPU()}}
}
function coordKey(x,y,z,name){return [Math.round(x*1000),Math.round(y*1000),Math.round(z*1000),name].join(':')}
function mapChains(){
 const lookup=new Map();for(let p of trace){let k=coordKey(p.ox,p.oy,p.oz,p.atom),old=lookup.get(k);if(!old)lookup.set(k,p.entity);else if(old!==p.entity)lookup.set(k,'ambiguous')}
 let votes=new Map();
 for(let a of model.selectedAtoms({})){let name=a.atom||'';if(!['CA','P'].includes(name))continue;let x=lookup.get(coordKey(a.x,a.y,a.z,name));if(!x||x==='ambiguous')continue;let ch=a.chain||'';if(!votes.has(ch))votes.set(ch,new Set());votes.get(ch).add(x)}
 sourceChainMap=new Map([...votes].filter(([c,z])=>z.size===1).map(([c,z])=>[c,[...z][0]]));
}
function renderModel(){
 if(!cifText)return;
 const representation=$('representation').value;
 if(representation==='trace'||typeof $3Dmol==='undefined'){
  mode='cpu';$('webgl').hidden=true;$('cpu').hidden=false;if(viewer)viewer.spin(false);$('modelStatus').textContent=trace.length.toLocaleString()+' genuine backbone atoms · CPU projection · entity colors · no surface or full atomic rendering';drawCPU();animateCPU();return;
 }
 try{
  $('webgl').hidden=false;$('cpu').hidden=true;
  if(!viewer)viewer=$3Dmol.createViewer($('webgl'),{backgroundColor:'#112337',antialias:true});
  // A representation switch updates the existing model, not a second load.
  if(!model){viewer.clear();model=viewer.addModel(cifText,'cif');mapChains();viewer.zoomTo()}
  mode='webgl';applyStyle();viewer.resize();viewer.render();viewer.spin($('spin').checked?'y':false);
 }catch(e){mode='cpu';$('representation').value='trace';$('webgl').hidden=true;$('cpu').hidden=false;$('modelStatus').textContent='WebGL unavailable: actual CPU backbone fallback ('+trace.length+' atoms).';drawCPU();animateCPU()}
}
function applyStyle(){
 if(mode!=='webgl'||!viewer||!model){drawCPU();return}
 let rep=$('representation').value;if(rep==='trace'){renderModel();return}
 if((rep==='stick'||rep==='sphere')&&currentStruct.atomCount>50000){rep='cartoon';$('representation').value='cartoon'}
 const st=(c,opacity)=>rep==='stick'?{stick:{color:c,radius:.16,opacity}}:rep==='sphere'?{sphere:{color:c,scale:.43,opacity}}:{cartoon:{color:c,opacity}};
 viewer.setStyle({},st('#648499',focusEntity ? .25 : 1));
 for(let [ch,id] of sourceChainMap){let i=currentStruct.entities.findIndex(z=>z.id===id),active=!focusEntity||focusEntity===id;viewer.setStyle({chain:ch},st(active?color(i):'#365369',active?1:.15))}
 viewer.render();$('modelStatus').textContent=currentStruct.id+' assembly 1 · '+trace.length.toLocaleString()+' genuine backbone atoms · WebGL '+rep+' · '+sourceChainMap.size+' coordinate-matched chain/entity assignments'+(focusEntity?' · entity '+focusEntity+' highlighted':'');
}
function drawCPU(){
 const v=$('cpu');if(v.hidden)return;let c=v.getContext('2d'),dpr=Math.min(devicePixelRatio||1,2),w=v.clientWidth*dpr,h=v.clientHeight*dpr;if(!w||!h)return;if(v.width!==w||v.height!==h){v.width=w;v.height=h}c.clearRect(0,0,w,h);if(!trace.length)return;
 let radius=1;for(let p of trace)radius=Math.max(radius,Math.hypot(p.x,p.y,p.z));let scale=Math.min(w,h)*.42/radius*zscale,cX=Math.cos(ax),sX=Math.sin(ax),cY=Math.cos(ay),sY=Math.sin(ay),ts=trace.map(p=>{let x=p.x*cY+p.z*sY,z=-p.x*sY+p.z*cY,y=p.y*cX-z*sX;return {...p,x:w/2+x*scale,y:h/2+y*scale,z:p.y*sX+z*cX}}),edges=[];
 for(let i=1;i<ts.length;i++){let a=ts[i-1],b=ts[i];if(a.chain===b.chain&&b.r===a.r+1&&a.atom===b.atom&&Math.hypot(trace[i].x-trace[i-1].x,trace[i].y-trace[i-1].y,trace[i].z-trace[i-1].z)<(a.atom==='P'?9:6))edges.push([a,b,(a.z+b.z)/2])}
 edges.sort((a,b)=>a[2]-b[2]);c.lineCap='round';for(let [a,b,z] of edges){let i=currentStruct.entities.findIndex(t=>t.id===a.entity);c.strokeStyle=color(i);c.globalAlpha=focusEntity&&a.entity!==focusEntity ? .13 : .7+.25*(z/radius+1)/2;c.lineWidth=Math.max(1.2,Math.min(4,scale*.65))*dpr;c.beginPath();c.moveTo(a.x,a.y);c.lineTo(b.x,b.y);c.stroke()}c.globalAlpha=1;
}
function animateCPU(){if(frameId)cancelAnimationFrame(frameId);frameId=null;if(mode==='cpu'&&$('spin').checked){const step=()=>{if(mode!=='cpu'||!$('spin').checked){frameId=null;return}ay+=.009;drawCPU();frameId=requestAnimationFrame(step)};frameId=requestAnimationFrame(step)}}
$('cpu').onpointerdown=e=>{drag=[e.clientX,e.clientY];$('cpu').setPointerCapture(e.pointerId)};
$('cpu').onpointermove=e=>{if(!drag)return;ay+=(e.clientX-drag[0])*.01;ax+=(e.clientY-drag[1])*.01;drag=[e.clientX,e.clientY];drawCPU()};
$('cpu').onpointerup=$('cpu').onpointercancel=()=>drag=null;
$('cpu').addEventListener('wheel',e=>{e.preventDefault();zscale=Math.max(.4,Math.min(6,zscale*Math.exp(-e.deltaY*.001)));drawCPU()},{passive:false});
window.addEventListener('resize',()=>{if(viewer&&mode==='webgl'){viewer.resize();viewer.render()}else drawCPU()});
function drawCatalog(){
 cpFiltered=C.filterComplex(D.complexes,{query:$('complexSearch').value,evidence:$('complexEvidence').value,type:$('complexType').value,scope:$('complexScope').value,selectedIds:S.genes[selected].ids,atlasIds,partners:D.partners});
 let sort=$('complexSort').value;cpFiltered.sort((a,b)=>sort==='name'?a.name.localeCompare(b.name):sort==='distinct'?b.distinctProteins-a.distinctProteins||a.name.localeCompare(b.name):(!C.finite(a.proteinCopies)-!C.finite(b.proteinCopies))||(b.proteinCopies||0)-(a.proteinCopies||0)||a.name.localeCompare(b.name));
 let max=Math.max(1,Math.ceil(cpFiltered.length/25));cpPage=Math.max(0,Math.min(cpPage,max-1));$('catalogStatus').textContent=cpFiltered.length+' matching complex records · '+cpFiltered.filter(r=>r.physical).length+' physical evidence';
 $('complexTable').innerHTML='<thead><tr><th>Record</th><th>Assembly</th><th>Distinct proteins</th><th>Known protein copies</th><th>Protein-only mass kDa</th><th>Evidence / source</th><th>PDB links</th></tr></thead><tbody>'+cpFiltered.slice(cpPage*25,(cpPage+1)*25).map(r=>'<tr><td><button data-id="'+r.id+'">'+r.id+'</button></td><td>'+E(r.name)+'<br><small>'+E(r.type)+'</small></td><td>'+r.distinctProteins+'</td><td>'+fmt(r.proteinCopies)+'</td><td>'+fmt(r.proteinMassKda)+'</td><td>'+badge(r)+'<br><small>'+E(r.evidenceCode)+'</small></td><td>'+r.pdb.length+'</td></tr>').join('')+'</tbody>';
 $('complexTable').querySelectorAll('button').forEach(b=>b.onclick=()=>{chooseComplex(b.dataset.id);$('complexDetail').scrollIntoView({behavior:'smooth',block:'start'})});$('complexPage').textContent='Page '+(cpPage+1)+' / '+max;$('complexPrev').disabled=cpPage===0;$('complexNext').disabled=cpPage>=max-1;
}
function chooseComplex(id){
 let r=rowsById.get(id);if(!r)return;cpSelected=id;history.replaceState(null,'','?gene='+encodeURIComponent(selected)+'&complex='+encodeURIComponent(id)+location.hash);
 // SVG is a composition wheel, never a contact or spatial model. Group repetitions by exact protein identity.
 let ps=r.proteins,n=ps.length,rad=n>18?125:100,sz=n>18?320:260,center=sz/2;
 let svg='<svg viewBox="0 0 '+sz+' '+sz+'" role="img" aria-label="Nonspatial composition diagram">'+
 '<circle cx="'+center+'" cy="'+center+'" r="37" fill="#1d3549" stroke="#8bb2c6"/><text x="'+center+'" y="'+(center-5)+'" fill="#dcebf5" font-size="10" text-anchor="middle">'+E(r.id)+'</text><text x="'+center+'" y="'+(center+10)+'" fill="#94dcce" font-size="11" text-anchor="middle">'+(r.proteinCopies===null?'?':r.proteinCopies)+' copies</text>';
 ps.forEach((p,i)=>{let a=2*Math.PI*i/Math.max(1,n)-Math.PI/2,x=center+rad*Math.cos(a),y=center+rad*Math.sin(a),pname=D.partners[p.base]?.symbol||p.base,rr=n>30?7:n>18?9:Math.min(17,10+(p.n||0));svg+='<line x1="'+center+'" y1="'+center+'" x2="'+x+'" y2="'+y+'" stroke="#496b84" stroke-dasharray="2 4"/><g data-prot="'+E(p.base)+'" tabindex="0" role="button"><circle cx="'+x+'" cy="'+y+'" r="'+rr+'" fill="'+color(i)+'" stroke="#efffff"/><text x="'+x+'" y="'+(y+3)+'" text-anchor="middle" font-size="'+(n>20?7:9)+'" fill="#12263b">'+(p.n??'?')+'</text><title>'+E(pname+' · '+p.id+' · copy count '+(p.n??'unknown'))+'</title>'+(n<=12?'<text x="'+x+'" y="'+(y+(y>center?rr+11:-rr-4))+'" text-anchor="middle" fill="#c8e0eb" font-size="8">'+E(pname.split(' ')[0])+'</text>':'')+'</g>'});
 svg+='</svg><p class="complex-note">Nonspatial composition wheel: labeled copies from the source, not contacts, orientations or binding energies.</p>';
 let pdocs=r.pdb.map(d=>'<a href="https://www.rcsb.org/structure/'+d.id+'">'+E(d.id+' · '+d.relation)+'</a>'+(structById.has(d.id)?' <button data-structure="'+d.id+'">View actual</button>':'')).join(' · ');
 $('complexDetail').innerHTML='<h3>'+E(r.name)+' · '+E(id)+'</h3><p>'+badge(r)+' · '+E(r.type)+' · '+r.distinctProteins+' distinct parent protein accessions · '+fmt(r.proteinCopies)+' protein copies</p><div class="composition"><div>'+svg+'</div><div class="table-wrap"><table><thead><tr><th>Source protein</th><th>Copy count</th><th>Atlas partner</th></tr></thead><tbody>'+ps.map(p=>{let z=D.partners[p.base]||{};return '<tr><td><a href="https://www.uniprot.org/uniprotkb/'+encodeURIComponent(p.base)+'/entry">'+E(z.symbol||p.base)+'</a><br><small>'+E(p.id)+'</small></td><td>'+E(p.n??'unknown')+'</td><td>'+(z.atlasGenes?.map(g=>'<button data-gene="'+E(g)+'">'+E(g)+'</button>').join(' ')||'—')+'</td></tr>'}).join('')+'</tbody></table></div></div><p class="quiet small">Raw source participants: '+E(r.rawParticipants)+'</p>'+(r.assemblyNote?'<p>'+E(r.assemblyNote.slice(0,700))+(r.assemblyNote.length>700?'…':'')+'</p>':'')+'<p><a href="https://www.ebi.ac.uk/complexportal/complex/'+id+'">Complex Portal record ↗</a> · '+E(r.evidenceCode)+(r.evidence?' · '+E(r.evidence):'')+'</p><p>Structural cross-references (source relation kept): '+(pdocs||'None in source')+'</p><p>Referenced publications: '+(r.pmids.slice(0,10).map(p=>'<a href="https://pubmed.ncbi.nlm.nih.gov/'+p+'/">'+p+'</a>').join(' · ')||'No PMID link in source')+'</p>';
 $('complexDetail').querySelectorAll('[data-gene]').forEach(b=>b.onclick=()=>{chooseGene(b.dataset.gene);$('geneProfile').scrollIntoView({behavior:'smooth',block:'start'})});
 $('complexDetail').querySelectorAll('[data-prot]').forEach(b=>{const fn=()=>{let g=D.partners[b.dataset.prot]?.atlasGenes?.[0];if(g)chooseGene(g);else $('complexDetail').querySelector('h3').title='Protein '+b.dataset.prot};b.onclick=fn;b.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();fn()}}});
 $('complexDetail').querySelectorAll('[data-structure]').forEach(b=>b.onclick=()=>selectStructure(b.dataset.structure));
}
function drawRanks(){
 let q=$('rankSearch').value.trim().toLowerCase(),tier=$('tierScope').value,matched=$('hasComplex').checked,k=$('rankMeasure').value;
 rankFiltered=C.rank(Object.entries(S.genes).filter(([g,z])=>(!q||g.toLowerCase().includes(q)||M.genes[g].name.toLowerCase().includes(q))&&(tier==='all'||M.genes[g].tier.startsWith(tier))&&(!matched||z.complexCount!==null)),k);let max=Math.max(1,Math.ceil(rankFiltered.length/25));rankPage=Math.max(0,Math.min(rankPage,max-1));
 $('rankStatus').textContent=rankFiltered.length+' source genes · missing values last · '+'non-atlas annotated background n='+D.meta.counts.backgroundCovered;
 $('rankTable').innerHTML='<thead><tr><th>Gene</th><th>Mechanistic tier</th><th>Curated</th><th>Physical</th><th>Largest distinct</th><th>Largest known copies</th><th>Unique co-members</th><th>Largest protein mass kDa</th><th>Annotated domains</th><th>Length aa</th><th>Assembly models</th><th>UniProt subunit</th></tr></thead><tbody>'+rankFiltered.slice(rankPage*25,(rankPage+1)*25).map(([g,z])=>'<tr><td><button data-g="'+E(g)+'">'+E(g)+'</button></td><td>'+E(M.genes[g].tier)+'</td><td>'+fmt(z.complexCount)+'</td><td>'+fmt(z.physicalCount)+'</td><td>'+fmt(z.maxDistinct)+'</td><td>'+fmt(z.maxKnownCopies)+'</td><td>'+fmt(z.coMembers)+'</td><td>'+fmt(z.maxKnownMassKda)+'</td><td>'+fmt(z.domainCount)+'</td><td>'+fmt(z.sequenceLength)+'</td><td>'+z.structures.length+'</td><td>'+(z.sourceSubunit?'●':'—')+'</td></tr>').join('')+'</tbody>';
 $('rankTable').querySelectorAll('button').forEach(b=>b.onclick=()=>{chooseGene(b.dataset.g);$('geneProfile').scrollIntoView({behavior:'smooth',block:'start'})});$('rankPage').textContent='Page '+(rankPage+1)+' / '+max;$('rankPrev').disabled=rankPage===0;$('rankNext').disabled=rankPage>=max-1;
}
Promise.all(['complex-data.json','complex-summary-data.json','complex-structures.json','mechanism-data.json'].map(f=>fetch(f).then(r=>{if(!r.ok)throw Error(f+' '+r.status);return r.json()}))).then(([a,b,c,d])=>{D=a;S=b;P=c;M=d;init()}).catch(e=>{$('head').textContent='Unable to load assembly data: '+e.message});
