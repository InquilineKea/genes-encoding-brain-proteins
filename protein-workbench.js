'use strict';
const $=id=>document.getElementById(id), esc=x=>String(x??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt=(x,n=2)=>x===null||x===undefined||!Number.isFinite(+x)?'—':(+x).toFixed(n);
let data, gene, current, points=[], modelToken=0, angleX=.42, angleY=.6, zoom=1, drag=null, modelCache=new Map(), viewport=$('structure'), ctx=viewport.getContext('2d');
const metric=(n,label)=>'<div><div class="metric">'+esc(n)+'</div><small>'+esc(label)+'</small></div>';
const unknown=t=>'<p class="unknown">'+esc(t)+'</p>';
const chip=t=>'<span class="pill">'+esc(t)+'</span>';
const link=(url,label)=>'<a href="'+esc(url)+'" target="_blank" rel="noopener">'+esc(label)+'</a>';
const locBins=[
 ['nucleus','Nucleus', /nuclear|nucleus|nucleolus|chromosom|chromatin/i,150,100],
 ['soma','Cytosol / cytoplasm', /cytoplasm|cytosol|cytoplasmic|cytoskeleton/i,95,171],
 ['mito','Mitochondria', /mitochondri/i,198,176],
 ['er','ER / Golgi', /endoplasmic reticulum|golgi/i,145,144],
 ['membrane','Cell membrane', /plasma membrane|cell membrane|cell surface|basolateral|apical membrane/i,283,95],
 ['dendrite','Dendrite / spine', /dendrit|postsynap|spine/i,54,55],
 ['axon','Axon / presynapse', /axon|presynap|synaptic vesicle|bouton/i,343,221],
 ['endo','Endosomes / lysosomes',/endosom|lysosom|phagosome|autophago/i,195,110],
 ['outside','Extracellular',/extracellular|secreted|external side/i,340,48]
];
function renderLocation(p,g){
 const orig=(g.localization||[]).filter(x=>x.term);
 const go=(p.goCC||'').split('; ').filter(Boolean).map(s=>({term:s,source:'UniProt GO CC'}));
 const cc=(p.location||'').replace(/^SUBCELLULAR LOCATION:\s*/,'').replace(/\{[^{}]*\}/g,'').split(/[.;]/).map(s=>s.trim()).filter(Boolean).filter(s=>s.length<180).map(s=>({term:s,source:'UniProt CC'}));
 const all=[...orig,...go,...cc], uniq=[...new Map(all.map(x=>[x.term.toLowerCase(),x])).values()];
 const counts=locBins.map(([id,label,re,x,y])=>({id,label,x,y,n:uniq.filter(t=>re.test(t.term)).length}));
 $('localization-graphic').innerHTML='<svg viewBox="0 0 400 278" role="img" aria-label="Schematic neuron with highlighted annotated compartments"><defs><radialGradient id="soma"><stop stop-color="#2e5368"/><stop offset="1" stop-color="#183049"/></radialGradient></defs><g fill="none" stroke="#50758d" stroke-width="5" stroke-linecap="round"><path d="M120 96Q70 85 38 42 M108 125Q70 139 29 121 M125 172Q78 205 49 244 M190 194Q240 209 278 218T377 232 M175 90Q203 50 229 34 M195 113Q236 79 282 90"/></g><ellipse cx="148" cy="143" rx="70" ry="67" fill="url(#soma)" stroke="#759bb0"/><circle cx="143" cy="110" r="24" fill="#183245" stroke="#7293aa"/><path d="M110 143Q140 128 171 145M112 151Q140 137 172 156" fill="none" stroke="#789ca7"/><ellipse cx="198" cy="176" rx="16" ry="7" fill="#44506f" transform="rotate(-22 198 176)"/>'+counts.map(b=>'<g><circle cx="'+b.x+'" cy="'+b.y+'" r="'+(b.n?Math.min(13,6+b.n):4)+'" fill="'+(b.n?'#79f5d4':'#3c5468')+'" '+(b.n?'stroke="#ccfff4" stroke-width="1.5"':'')+'/><title>'+esc(b.label+': '+b.n+' annotation terms')+'</title></g>').join('')+'<text x="8" y="269" fill="#9bb4c8" font-size="10">Schematic — location annotations, not a localization experiment</text></svg>';
 $('localization').innerHTML=(counts.some(b=>b.n)?'<div class="chips">'+counts.filter(b=>b.n).map(b=>'<span>'+esc(b.label)+' · '+b.n+'</span>').join('')+'</div>':unknown('No matched compartment terms in the reference annotation.'))+'<p class="note">Highlighted categories are grouped from '+uniq.length+' distinct annotation terms. Categories overlap; counts are not probabilities, and many locations are not neuron-specific.</p><details><summary>Inspect reference localization ('+uniq.length+' terms)</summary><ul class="loclist">'+uniq.map(t=>'<li>'+esc(t.term)+' <small> · '+esc(t.source)+(t.type?' · '+esc(t.type):'')+'</small></li>').join('')+'</ul><p>'+esc(p.location||'No reviewed location comment available.')+'</p></details>';
 const backgrounds=data.meta.locationBackground;
 if(backgrounds){
 const a=backgrounds.atlas,b=backgrounds.reviewedHuman;
 $('localization').innerHTML+='<details><summary>Compare location annotation prevalence across proteomes</summary><p class="note">Unique reviewed accessions, only proteins with a CC annotation in the denominator. Atlas '+a.annotated.toLocaleString()+' / '+a.n.toLocaleString()+'; reviewed human '+b.annotated.toLocaleString()+' / '+b.n.toLocaleString()+'. Categories overlap and annotation frequency is not biological occupancy.</p><table><thead><tr><th>Compartment</th><th>Atlas</th><th>Human background</th></tr></thead><tbody>'+counts.map(q=>'<tr><td>'+esc(q.label)+'</td><td>'+fmt(a.counts[q.id]/a.annotated*100,1)+'%</td><td>'+fmt(b.counts[q.id]/b.annotated*100,1)+'%</td></tr>').join('')+'</tbody></table></details>';
 }

}
function renderTurnover(p){
 const m=data.meta.sources.turnover, t=p.turnover||[];
 if(!t.length){$('turnover').innerHTML=unknown('No exact accession match in the measured dSILAC cohort. Protein half-life is unknown here.');return}
 $('turnover').innerHTML=t.map(r=>{
 const pct=(r.rank-1)/(m.n-1)*100;
 const row=(x,s)=>'<tr><td>'+s+'</td><td>'+fmt(x)+' d</td><td>'+fmt(x&&x>0?Math.log(2)/x:null,3)+' d⁻¹</td></tr>';
 return '<div class="metric-row">'+metric(fmt(r.averageDays)+' d','Source average half-life')+metric(fmt(pct,1)+'th','Measured cohort percentile')+'</div><div class="bar"><b style="width:'+pct+'%"></b></div><p class="note">Across '+m.n.toLocaleString()+' measured human iPSC-neuron proteins: median '+fmt(m.medianDays)+' d; upper decile threshold '+fmt(m.p90Days)+' d.</p><table><thead><tr><th>Condition</th><th>Half-life</th><th>k = ln2 / t½</th></tr></thead><tbody>'+row(r.motorDays,'Motor neurons')+row(r.corticalDays,'Cortical neurons')+'</tbody></table>'+(pct>=90?'<p class="callout">Slow turnover relative to this measured cohort (upper 10%). Not proof of extreme in-vivo lifelong persistence.</p>':'')}).join('')+'<p class="note">Measured dSILAC in human induced pluripotent stem-cell-derived neurons. Rate assumes first-order turnover, not enzyme activity or an in-vivo absolute lifetime. '+link('https://neuronprofile.com/protein-turnover/','Source table')+'</p>';
}
function renderSrsf1(g){
 const s=g.srsf1||{}, eventNames={SE:'Skipped exon',MXE:'Mutually exclusive exons',A3SS:'Alternative acceptor',A5SS:'Alternative donor',RI:'Retained intron'};
 $('srsf1').innerHTML=['K562','HepG2'].map(cell=>{
 const x=s[cell]; if(!x)return '<h3>'+cell+'</h3>'+unknown('No matched tested event in this rMATS file. Not evidence of resistance.');
 const rows=x.events.map(r=>'<tr><td>'+esc(eventNames[r.event]||r.event)+'<br><small>'+esc(r.chr+':'+Object.values(r.coords).join('/'))+'</small></td><td>'+fmt(r.deltaPSI*100,1)+' pp</td><td>'+esc(r.fdr.toExponential(2))+'</td><td>'+esc(r.group1)+' / '+esc(r.group2)+'</td></tr>').join('');
 return '<h3>'+cell+' · '+x.significant+' / '+x.tested+' tested events</h3><div class="bar"><b style="width:'+Math.min(100,x.significant/x.tested*100)+'%"></b></div>'+(x.significant?'<details open><summary>Events passing FDR ≤ 0.05 and |ΔPSI| ≥ 10 pp</summary><table><thead><tr><th>Event / hg19 coordinates</th><th>ΔPSI</th><th>FDR</th><th>Inclusion groups</th></tr></thead><tbody>'+rows+'</tbody></table></details>':'<p class="note">No event passed these cutoffs among the tested events.</p>')+'<p class="note">'+link(data.meta.sources.srsf1[cell].url,'ENCODE rMATS source')+'</p>';
 }).join('')+'<p class="note">Direct shRNA perturbation RNA-seq in human transformed cells, not neurons. Source ΔPSI = inclusion level group 1 minus group 2; group order preserved, not reinterpreted. Gene-ID join; source coordinates are hg19 and not aligned to the GRCh38 structure. This is an observed response, not proof of direct binding, protein loss, or personal risk.</p>';
}
function renderOxidation(p){
 const x=p.oxidationComposition; if(!x){$('oxidation').innerHTML=unknown('No exact reviewed sequence matching the selected accession and length.');return}
 const fraction=x.sulfurFraction*100, w=x.trp/p.length*100;
 $('oxidation').innerHTML='<div class="metric-row">'+metric(fmt(fraction,2)+'%','Cys + Met (sulfur residues)')+metric(fmt(x.sulfurPercentile,1)+'th','Human reference percentile')+'</div><div class="bar"><b style="width:'+x.sulfurPercentile+'%"></b></div><table><thead><tr><th>Residue</th><th>Number</th><th>Sequence fraction</th></tr></thead><tbody><tr><td>Cysteine (thiol / redox)</td><td>'+x.cys+'</td><td>'+fmt(x.cys/p.length*100,2)+'%</td></tr><tr><td>Methionine (thioether)</td><td>'+x.met+'</td><td>'+fmt(x.met/p.length*100,2)+'%</td></tr><tr><td>Tryptophan (aromatic oxidation)</td><td>'+x.trp+'</td><td>'+fmt(w,2)+'% · '+fmt(x.trpPercentile,1)+'th percentile</td></tr></tbody></table><p class="note">Composition-only susceptibility proxy against '+data.meta.sources.sequence.n.toLocaleString()+' reviewed human sequences. Percentile ranks a chemical composition, not probability of oxidation. Residue accessibility, local ROS, cysteine coordination, repair, disulfides, protein partners and conformation can dominate actual damage.</p>';
}
function renderArchitecture(g){
 const a=g.architecture;
 $('architecture').innerHTML=a?'<div class="metric-row">'+metric(a.canonicalExons,'Representative exons')+metric(a.extraJunctions,'Additional junctions')+metric(a.codingTranscripts,'Coding transcripts')+'</div><p>Additional donors: '+a.extraDonors+' · additional acceptors: '+a.extraAcceptors+'. These are opportunities for isoform diversity, not estimates of defective splice fractions.</p><p class="note">No validated per-gene fragility estimate is implied. '+link('architecture.html?gene='+encodeURIComponent(gene),'Detailed exon and junction architecture')+'</p>':unknown('No stable gene architecture record.');
}
function renderSelected(){
 const g=data.genes[gene], p=g.proteins.find(x=>x.accession===current);
 $('selected').innerHTML='<div class="genehead"><strong>'+esc(gene)+'</strong><span class="name">'+esc(p?.name||g.name||'No exact protein mapping')+'</span>'+(p?chip(p.accession)+chip(p.length+' aa')+chip(fmt(p.massDa/1000,1)+' kDa')+link('comparison.html?gene='+encodeURIComponent(gene),'Compare evidence')+link('mechanism.html?gene='+encodeURIComponent(gene),'Cognitive evidence')+link('gallery.html?gene='+encodeURIComponent(gene),'Dual structure viewer')+link('complexes.html?gene='+encodeURIComponent(gene),'Protein assemblies')+link('https://www.uniprot.org/uniprotkb/'+p.accession+'/entry','UniProt')+(g.ensembl?link('https://www.proteinatlas.org/'+g.ensembl,'Human Protein Atlas'):''):'')+'</div>';
 renderSrsf1(g);renderSpliceReference(g);renderArchitecture(g);
 if(!p){['function','turnover','oxidation','localization'].forEach(x=>$(x).innerHTML=unknown('No exact reviewed-protein mapping.'));$('localization-graphic').innerHTML='';points=[];modelToken++;resetChem('No reviewed protein model.');$('structure-status').textContent='No exact protein model accession';draw();return}
 $('function').innerHTML='<p>'+esc(p.function||'Reviewed functional annotation not available.')+'</p><details><summary>Protein identifier / reference</summary>'+link('https://www.uniprot.org/uniprotkb/'+p.accession+'/entry','UniProt '+p.accession)+'</details>';
 renderLocation(p,g);renderTurnover(p);renderOxidation(p);renderModel(p);
}
function choose(s){
 const exact=Object.keys(data.genes).find(k=>k.toLowerCase()===s.trim().toLowerCase());if(!exact){$('selected').innerHTML=unknown('Unknown gene symbol. Choose an entry from the atlas list.');return}
 gene=exact;$('search').value=gene;const g=data.genes[gene];$('accession').innerHTML=g.proteins.length?g.proteins.map(p=>'<option value="'+esc(p.accession)+'">'+esc(p.accession+' · '+p.length+' aa')+'</option>').join(''):'<option>No reviewed accession</option>';
 current=g.proteins[0]?.accession;history.replaceState(null,'','?gene='+encodeURIComponent(gene));renderSelected();
}
const color=q=>q>=90?'#1957ca':q>=70?'#56c5da':q>=50?'#f8d34a':'#ec7d29';
function parsePdb(str){
 const out=[];
 for(const line of str.split(/\r?\n/)){
 if(!line.startsWith('ATOM  ')||line.slice(12,16).trim()!=='CA'||![' ','A'].includes(line[16]))continue;
 const x=+line.slice(30,38),y=+line.slice(38,46),z=+line.slice(46,54),q=+line.slice(60,66),r=+line.slice(22,26);
 if([x,y,z,q,r].every(Number.isFinite))out.push({x,y,z,q,r,chain:line[21]});
 }
 return out;
}
function prepare(raw){
 const n=raw.length, c=['x','y','z'].map(k=>raw.reduce((a,p)=>a+p[k],0)/n);
 return raw.map(p=>({...p,x:p.x-c[0],y:p.y-c[1],z:p.z-c[2]}));
}
async function renderModel(p){
 const token=++modelToken, a=p.accession;points=[]; resetChem();angleX=.42;angleY=.6;zoom=1;
 $('af-link').href='https://alphafold.ebi.ac.uk/entry/'+a;$('pdb-link').href='https://www.rcsb.org/search?request='+encodeURIComponent(JSON.stringify({query:{type:'terminal',service:'text',parameters:{attribute:'rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession',operator:'exact_match',value:a}},return_type:'polymer_entity'}));
 $('structure-status').textContent='Retrieving actual AlphaFold DB coordinates for '+a+'…';draw();
 try{
 let m=modelCache.get(a);
 if(!m){
 const r=await fetch('https://alphafold.ebi.ac.uk/api/prediction/'+a,{signal:AbortSignal.timeout(12000)});if(!r.ok)throw Error('model index unavailable');
 const list=await r.json(), meta=list.find(x=>x.pdbUrl&&x.uniprotAccession===a)||list.find(x=>x.pdbUrl);
 if(!meta)throw Error('no available PDB model');
 const coords=await fetch(meta.pdbUrl,{signal:AbortSignal.timeout(20000)});if(!coords.ok)throw Error('coordinate file unavailable');
 const pdb=await coords.text();const raw=parsePdb(pdb);if(raw.length<3)throw Error('no Cα coordinates');
 m={points:prepare(raw),meta,pdb};modelCache.set(a,m);if(modelCache.size>5)modelCache.delete(modelCache.keys().next().value);
 }
 if(token!==modelToken)return;
 points=m.points;
 const mean=points.reduce((n,p)=>n+p.q,0)/points.length;
 $('structure-status').textContent=points.length+' Cα residues · mean displayed pLDDT '+fmt(mean,1)+' · '+(m.meta.modelEntityId||a);
 $('structure-caption').textContent='Actual AlphaFold DB model '+(m.meta.modelEntityId||a)+' v'+(m.meta.latestVersion||'?')+'; Cα trace, colored by per-residue pLDDT. '+(points.length!==p.length?'Partial model ('+points.length+' of '+p.length+' aa). ':'')+'Predicted monomer, not experimental structure, oligomer, membrane orientation or motion. Drag to orbit; zoom controls below.';
 draw();chemModel={m,p,token};runChem();
 }catch(e){if(token!==modelToken)return;$('structure-status').textContent='Actual coordinates unavailable: '+e.message+'. Open AlphaFold DB for this accession.';$('structure-caption').textContent='No synthetic substitute is displayed.';resetChem('No actual structure available.');draw()}
}
function draw(){
 const dpr=Math.min(devicePixelRatio||1,2), w=viewport.clientWidth*dpr,h=viewport.clientHeight*dpr;if(!w||!h)return;
 if(viewport.width!==w||viewport.height!==h){viewport.width=w;viewport.height=h}
 ctx.clearRect(0,0,w,h);if(!points.length)return;
 const cX=Math.cos(angleX),sX=Math.sin(angleX),cY=Math.cos(angleY),sY=Math.sin(angleY);
 const radius=Math.max(1,...points.map(p=>Math.hypot(p.x,p.y,p.z)));
 const scale=Math.min(w,h)*.42/radius*zoom;
 const transformed=points.map(p=>{const x=p.x*cY+p.z*sY,z=-p.x*sY+p.z*cY,y=p.y*cX-z*sX;return {...p,x:w/2+x*scale,y:h/2+y*scale,z:p.y*sX+z*cX}});
 const edges=[];
 for(let i=1;i<transformed.length;i++){const a=transformed[i-1],b=transformed[i],ra=points[i-1],rb=points[i];if(a.chain===b.chain&&b.r===a.r+1&&Math.hypot(ra.x-rb.x,ra.y-rb.y,ra.z-rb.z)<6)edges.push([a,b,(a.z+b.z)/2])}
 edges.sort((a,b)=>a[2]-b[2]);ctx.lineCap='round';ctx.lineJoin='round';
 for(const [a,b,z] of edges){ctx.strokeStyle=$('chemColor').value==='exposure'?'#607689':color((a.q+b.q)/2);ctx.globalAlpha=.65+.35*(z/radius+1)/2;ctx.lineWidth=Math.max(1.2,Math.min(5,scale*.7))*dpr;ctx.beginPath();ctx.moveTo(a.x,a.y);ctx.lineTo(b.x,b.y);ctx.stroke()}
 ctx.globalAlpha=1;
 if($('chemColor').value==='exposure'||chemFocus){
   const allowed=new Map(chemFiltered().map(r=>[r.chain+':'+r.r,r]));
   for(const p of transformed){let r=allowed.get(p.chain+':'+p.r),sel=chemFocus&&chemFocus.r===p.r&&chemFocus.chain===p.chain;if((r&&$('chemColor').value==='exposure')||sel){ctx.beginPath();ctx.arc(p.x,p.y,(sel?7:Math.max(2.6,3.5+(r?.targetFraction||0)*3))*dpr,0,2*Math.PI);ctx.fillStyle=sel?'#ffffff':chemHue(r);ctx.globalAlpha=sel?1:.92;ctx.fill();if(sel){ctx.strokeStyle='#ffc68b';ctx.lineWidth=2*dpr;ctx.stroke();ctx.font=(12*dpr)+'px system-ui';ctx.fillStyle='#fff';ctx.fillText(chemFocus.aa+chemFocus.r,p.x+10*dpr,p.y-8*dpr)}}}
 }
 ctx.globalAlpha=1;
}
viewport.addEventListener('pointerdown',e=>{drag=[e.clientX,e.clientY];viewport.setPointerCapture(e.pointerId)});
viewport.addEventListener('pointermove',e=>{if(!drag)return;angleY+=(e.clientX-drag[0])*.012;angleX+=(e.clientY-drag[1])*.012;drag=[e.clientX,e.clientY];draw()});
viewport.addEventListener('pointerup',()=>drag=null);viewport.addEventListener('pointercancel',()=>drag=null);
function changeZoom(f){zoom=Math.max(.4,Math.min(5,zoom*f));draw()}
viewport.addEventListener('wheel',e=>{e.preventDefault();changeZoom(Math.exp(-e.deltaY*.001))},{passive:false});
$('zoom-in').onclick=()=>changeZoom(1.25);$('zoom-out').onclick=()=>changeZoom(.8);$('reset').onclick=()=>{zoom=1;angleX=.42;angleY=.6;draw()};
window.addEventListener('resize',draw);
function spin(){if($('spin').checked&&points.length&&!drag){angleY+=.009;draw()}requestAnimationFrame(spin)}requestAnimationFrame(spin);
async function init(){
 const r=await fetch('protein-workbench-data.json');if(!r.ok)throw Error('Evidence file unavailable');data=await r.json();
 const gs=Object.values(data.genes);
 $('coverage').innerHTML=[gs.length.toLocaleString()+' gene records',gs.filter(g=>g.proteins.length).length+' reviewed protein mappings',gs.filter(g=>g.proteins.some(p=>p.turnover)).length+' measured turnover',gs.filter(g=>g.srsf1).length+' SRSF1-tested genes'].map(chip).join('');
 $('genes').innerHTML=Object.keys(data.genes).sort().map(s=>'<option value="'+esc(s)+'">').join('');
 $('presets').innerHTML=['GRIN2B','CACNA1C','SHANK2','SRSF1','STXBP6','MAPK10'].filter(s=>data.genes[s]).map(s=>'<button data-gene="'+s+'">'+s+'</button>').join('');
 $('presets').onclick=e=>{if(e.target.dataset.gene)choose(e.target.dataset.gene)};
 $('go').onclick=()=>choose($('search').value);$('search').onkeydown=e=>{if(e.key==='Enter')choose($('search').value)};
 $('accession').onchange=()=>{current=$('accession').value;renderSelected()};
 const s=new URLSearchParams(location.search).get('gene');choose(s&&data.genes[s]?s:data.genes.GRIN2B?'GRIN2B':Object.keys(data.genes)[0]);
}


// Residue-resolved structural chemistry, from the actual coordinate file. Each request
// has an accession/selection token so late worker results cannot overwrite another gene.
let chemWorker=null,chemModel=null,chemData=null,chemFocus=null,chemFeatures=[],chemSequencePromise=null,chemSerial=0;
function resetChem(message='Waiting for the actual model…'){
 ++chemSerial;if(chemWorker){chemWorker.terminate();chemWorker=null}
 chemModel=null;chemData=null;chemFocus=null;chemFeatures=[];
 $('chemStatus').textContent=message;for(let id of ['chemStats','chemMap','chemSelected','chemTable'])$(id).innerHTML='';
}
function chemFiltered(){return (chemData?.residues||[]).filter(r=>(!$('confidentOnly').checked||r.q>=70)&&($('chemType').value==='all'||r.aa===$('chemType').value))}
const chemHue=r=>r.aa==='C'?'#ffd26c':r.aa==='M'?'#65ddd1':'#c6a6ff';
async function runChem(){
 if(!chemModel){$('chemStatus').textContent='No model loaded. Choose a reviewed protein with AlphaFold coordinates.';return}
 if(chemWorker)chemWorker.terminate();const serial=++chemSerial,{m,p,token}=chemModel;
 chemData=null;chemFocus=null;chemFeatures=[];$('chemStats').innerHTML='';$('chemMap').innerHTML='';$('chemSelected').innerHTML='';$('chemTable').innerHTML='';
 $('chemStatus').textContent='Calculating reactive-site solvent accessibility from actual model atoms…';
 try{
  if(!chemSequencePromise)chemSequencePromise=fetch('protein-sequence-features.json').then(r=>{if(!r.ok)throw Error('sequence lookup unavailable');return r.json()}).catch(()=>null);
  const seqs=await chemSequencePromise;if(serial!==chemSerial||token!==modelToken)return;
  const rec=seqs?.accessions?.[p.accession];chemWorker=new Worker('structure-chemistry-worker.js');
  chemWorker.onmessage=e=>{
   if(serial!==chemSerial||token!==modelToken)return;let x=e.data;
   if(x.type==='progress'){$('chemStatus').textContent='Calculated '+x.done+' / '+x.total+' reactive residues…';return}
   if(x.type==='error'){$('chemStatus').textContent=x.message;chemWorker?.terminate();chemWorker=null;return}
   chemData=x.result;chemData.matched=x.matched;chemFeatures=x.matched?(rec?.features||[]):[];
   $('chemStatus').textContent=chemData.atoms.toLocaleString()+' model heavy atoms · '+chemData.points+' sphere points per atom · '+chemData.residues.length+' mapped reactive residues'+(x.matched?' · exact sequence match to reviewed UniProt':' · model sequence incomplete or not exact; annotation overlay held')+(chemData.missingTarget?' · '+chemData.missingTarget+' incomplete targets held':'');
   chemWorker?.terminate();chemWorker=null;renderChem();
  };
  chemWorker.onerror=e=>{if(serial===chemSerial)$('chemStatus').textContent='Structural calculation unavailable: '+e.message;chemWorker?.terminate();chemWorker=null};
  chemWorker.postMessage({pdb:m.pdb,sequence:rec?.sequence||null,samples:Number($('sasaSamples').value)});
 }catch(e){if(serial===chemSerial)$('chemStatus').textContent=e.message}
}
function renderChem(){
 if(!chemData)return;let rs=chemFiltered(),types={C:'Cysteine · sulfur SG',M:'Methionine · sulfur SD',W:'Tryptophan · indole ring'};
 const grouped=['C','M','W'].map(k=>{let z=rs.filter(r=>r.aa===k),visible=z.filter(r=>r.targetArea>=10);return '<div><strong>'+z.length+'</strong><span>'+types[k]+'</span><small>'+visible.length+' with ≥10 Å² group SASA (display cutoff)</small></div>'});
 $('chemStats').innerHTML='<div class="chem-metrics">'+grouped.join('')+'</div><p class="note">Showing '+rs.length+' / '+chemData.residues.length+' calculated residues. Marker size in the 3D view indicates the accessible fraction of the target group atom-sphere area, not probability. Choose exposure coloring above.</p>';
 let n=chemModel?.p.length||Math.max(...rs.map(r=>r.r),1),L=43,W=660,T=18,H=120,hi=Math.max(...rs.map(x=>x.targetArea),10),px=r=>L+W*(r-1)/Math.max(n-1,1),py=v=>T+H-H*v/hi;
 let h='<svg viewBox="0 0 725 210" role="img" aria-label="Reactive residue target group accessibility along the protein"><rect x="'+L+'" y="'+T+'" width="'+W+'" height="'+H+'" fill="#172d3d" stroke="#3c5870"/>';
 for(let i=0;i<=4;i++){let v=hi*i/4;h+='<path d="M'+L+' '+py(v)+'H'+(L+W)+'" stroke="#35505d"/><text x="'+(L-6)+'" y="'+(py(v)+4)+'" fill="#a8bfcd" text-anchor="end" font-size="10">'+fmt(v,0)+'</text>'}
 for(let z of chemFeatures){if(!Number.isFinite(z.start)||!Number.isFinite(z.end))continue;let c=z.type==='Transmembrane'?'#b89bf4':z.type==='Domain'||z.type==='Repeat'?'#65d3bc':'#7899b0';h+='<rect x="'+px(z.start)+'" y="155" width="'+Math.max(1,px(z.end)-px(z.start))+'" height="9" fill="'+c+'" opacity=".8"><title>'+esc(z.type+' '+z.start+'–'+z.end+' '+z.description)+'</title></rect>'}
 for(let r of rs){let x=px(r.r),y=py(r.targetArea);h+='<circle data-r="'+esc(r.chain+':'+r.r)+'" cx="'+x+'" cy="'+y+'" r="3.2" fill="'+chemHue(r)+'" tabindex="0" role="button"><title>'+esc(r.aa+r.r+' · '+fmt(r.targetArea)+' Å² · pLDDT '+fmt(r.q,1))+'</title></circle>'}
 h+='<text x="9" y="83" transform="rotate(-90 9 83)" fill="#a8bfcd" font-size="10">group SASA (Å²)</text><text x="'+L+'" y="182" fill="#a8bfcd" font-size="10">1</text><text x="'+(L+W)+'" y="182" text-anchor="end" fill="#a8bfcd" font-size="10">'+n+' aa</text><text x="'+(L+W/2)+'" y="200" text-anchor="middle" fill="#a8bfcd" font-size="10">Model residue position · feature strip (if sequence exact)</text></svg>';
 $('chemMap').innerHTML=h;$('chemMap').querySelectorAll('[data-r]').forEach(t=>{let f=()=>selectChem(t.dataset.r);t.onclick=f;t.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();f()}}});
 $('chemTable').innerHTML='<thead><tr><th>Position</th><th>Target SASA Å²</th><th>Residue SASA Å²</th><th>pLDDT</th><th>Contacting residues ≤4 Å</th></tr></thead><tbody>'+rs.slice().sort((a,b)=>b.targetArea-a.targetArea).map(r=>'<tr><td><button data-r="'+esc(r.chain+':'+r.r)+'" style="color:'+chemHue(r)+'">'+esc(r.aa+r.r)+'</button></td><td>'+fmt(r.targetArea,1)+'</td><td>'+fmt(r.area,1)+'</td><td>'+fmt(r.q,1)+'</td><td>'+r.contactCount+(r.disulfideCandidate?' · close SG pair':'')+'</td></tr>').join('')+'</tbody>';
 $('chemTable').querySelectorAll('[data-r]').forEach(t=>t.onclick=()=>selectChem(t.dataset.r));draw();
}
function selectChem(k){
 let r=(chemData?.residues||[]).find(x=>x.chain+':'+x.r===k);if(!r)return;chemFocus=r;$('chemColor').value='exposure';
 let f=chemFeatures.filter(x=>x.start<=r.r&&x.end>=r.r);
 $('chemSelected').innerHTML='<div class="chem-focus"><h3 style="color:'+chemHue(r)+'">'+esc(r.aa+r.r)+' · selected residue</h3><p>Group exposure '+fmt(r.targetArea,2)+' Å²; full residue '+fmt(r.area,2)+' Å²; model pLDDT '+fmt(r.q,1)+'. '+(f.length?'Reviewed features: '+esc(f.map(x=>x.type+' '+x.description).join(' · ')):'No exact overlapping feature annotation.')+'</p><p>Nearby residues within 4 Å of target atoms: '+esc(r.contacts.map(x=>x.aa+x.r+' '+x.atom+' '+fmt(x.d,2)+' Å').join(' · ')||'None')+'</p>'+(r.disulfideCandidate?'<p>Geometric SG–SG candidate: C'+r.disulfideCandidate.r+' at '+fmt(r.disulfideCandidate.d,2)+' Å. Not a verified disulfide.</p>':'')+'</div>';draw();
}
$('sasaRun').onclick=runChem;$('confidentOnly').onchange=renderChem;$('chemType').onchange=renderChem;$('chemColor').onchange=draw;

let spliceReferencePromise,spliceSequence=0;
async function renderSpliceReference(g){
 const token=++spliceSequence;$('spliceReference').innerHTML='<p class="note">Loading cell-line-specific matched event-count references…</p>';
 if(!g.ensembl){$('spliceReference').innerHTML='<p class="note">No stable gene ID for comparison.</p>';return}
 try{
  if(!spliceReferencePromise)spliceReferencePromise=fetch('splice-perturbation-reference.json').then(r=>{if(!r.ok)throw Error(r.status);return r.json()});
  const ref=await spliceReferencePromise;if(token!==spliceSequence)return;
  let h='<h3>Compared with standard tested genes</h3><p class="note">Matched non-atlas genes with 0.5–2× the target’s number of tested rMATS rows, in each cell line separately. The passing-event fraction is measured here; it is not a neuron-specific fragility score. Rows can be correlated and are not independent trials.</p>';
  for(let [cell,d] of Object.entries(ref.cellLines)){
   let r=d.rows.find(x=>x[0]===g.ensembl);
   if(!r){h+='<p class="note">'+cell+': exact stable gene ID not present among tested rows.</p>';continue}
   let n=r[1],s=r[2],cmp=d.rows.filter(x=>!x[3]&&x[1]>=n/2&&x[1]<=n*2),vals=cmp.map(x=>x[2]/x[1]).sort((a,b)=>a-b),v=s/n;
   let q=t=>{let i=(vals.length-1)*t;return vals.length?vals[Math.floor(i)]+(vals[Math.ceil(i)]-vals[Math.floor(i)])*(i-Math.floor(i)):null},p=cmp.length>=30?100*(vals.filter(x=>x<v).length+.5*vals.filter(x=>x===v).length)/vals.length:null;
   h+='<div class="splice-benchmark"><h4>'+cell+' · '+s+'/'+n+' ('+fmt(100*v,1)+'%)</h4><p>Compared with '+cmp.length.toLocaleString()+' matched non-atlas genes (of '+d.rows.length.toLocaleString()+' tested). Median '+(q(.5)===null?'—':fmt(100*q(.5),1)+'%')+'; IQR '+(q(.25)===null?'—':fmt(100*q(.25),1)+'–'+fmt(100*q(.75),1)+'%')+'; matched midrank '+(p===null?'held':fmt(p,1)+'th percentile')+'.</p><div class="bar"><b style="width:'+Math.min(100,v*100)+'%"></b></div><table><thead><tr><th>Event class</th><th>Passing / tested</th></tr></thead><tbody>'+Object.entries(r[4]).map(([k,z])=>'<tr><td>'+esc(({SE:'Skipped exon',A3SS:'Alternative acceptor',A5SS:'Alternative donor',MXE:'Mutually exclusive exon',RI:'Retained intron'})[k]||k)+'</td><td>'+z[1]+' / '+z[0]+'</td></tr>').join('')+'</tbody></table></div>';
  }
  $('spliceReference').innerHTML=h;
 }catch(e){if(token===spliceSequence)$('spliceReference').textContent='Reference comparison unavailable: '+e.message}
}
init().catch(e=>{$('coverage').textContent=e.message});
