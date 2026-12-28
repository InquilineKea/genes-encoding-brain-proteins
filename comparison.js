'use strict';
const C=CompareCore,$=id=>document.getElementById(id),E=x=>String(x??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));const fmt=(x,n=2)=>C.finite(x)?(Math.abs(x)>1000?x.toLocaleString(undefined,{maximumFractionDigits:n}):String(Number(x.toFixed(n)))):'—';
let D,A,filtered=[],page=0,pins=['GRIN2B','SHANK2','STXBP6','ATXN2L'],pal=['#68e5d0','#ffbf78','#a4a6ff','#f18fb8','#b5dc89','#79aefa'],npage=30;
const presets=[['Slow renewal × oxidative chemistry','turnoverPct','sulfurPct','turnoverOx',false,false],['Splicing architecture × SRSF1','junctionPct','srsf1Sig','srsf1',false,false],['Cortical vs motor turnover','corticalHalfLife','motorHalfLife','none',true,true],['Conservation × gene complexity','mouseIdentity','extraJunctions','none',false,false],['Regulatory diversity','brainE','brainS','none',false,false],['Complex assembly breadth','maxDistinct','coMembers','none',false,false],['Cortex RNA × developmental change','prenatalMedian','postnatalMedian','none',true,true]];
const label=k=>C.metrics[k]?.[0]||k;
const metric=(g,k)=>D.genes[g]?.metrics[k];
const href=(p,g)=>p+'.html?gene='+encodeURIComponent(g);
const chip=(p,g,txt)=>'<a href="'+href(p,g)+'">'+E(txt)+'</a>';
function init(){
 A=Object.entries(D.genes);
 const opts=Object.entries(C.metrics).map(([k,v])=>'<option value="'+k+'">'+E(v[0])+' · '+E(v[1])+'</option>').join('');
 for(let k of ['x','y','rank'])$(k).innerHTML=opts;
 $('loc').innerHTML+=Object.entries(C.locNames).map(([k,v])=>'<option value="'+k+'">'+E(v)+'</option>').join('');
 $('region').innerHTML=['CORTEX','DFC','STC','VFC','HIP','STR','CBC','AMY'].map(k=>'<option>'+k+'</option>').join('');
 $('genes').innerHTML=A.map(([g,z])=>'<option value="'+E(g)+'">'+E(z.name)+'</option>').join('');
 $('presets').innerHTML=presets.map((p,i)=>'<button data-preset="'+i+'">'+E(p[0])+'</button>').join('');
 $('presets').querySelectorAll('button').forEach(b=>b.onclick=()=>preset(+b.dataset.preset));
 ['x','y','color','cohort','loc','require','logx','logy','rank','direction'].forEach(id=>$(id).onchange=()=>{page=0;render()});
 $('query').oninput=()=>{page=0;render()};$('region').onchange=drawDevelopment;$('pathMin').onchange=drawPathMap;for(let k of ['refRatio','refLocation','refMetric','refExclude'])$(k).onchange=drawReference;$('refLocation').innerHTML+=Object.entries(C.locNames).map(([k,v])=>'<option value="'+k+'">'+E(v)+'</option>').join('');loadReference();
 $('add').onclick=()=>pin($('pinSearch').value,true);$('pinSearch').onkeydown=e=>{if(e.key==='Enter')pin(e.target.value,true)};
 $('reset').onclick=()=>{pins=['GRIN2B','SHANK2','STXBP6','ATXN2L'].filter(g=>D.genes[g]);render()};
 $('clear').onclick=()=>{pins=[];render()};
 $('prev').onclick=()=>{page=Math.max(0,page-1);drawMatrix()};$('next').onclick=()=>{page++;drawMatrix()};
 $('export').onclick=()=>download(pins.map(g=>[g,D.genes[g]]),'pinned-proteins.csv');
 $('exportAll').onclick=()=>download(filtered,'filtered-proteins.csv');
 const qs=new URLSearchParams(location.search);let g=qs.get('gene');if(g&&D.genes[g]&&!pins.includes(g))pins=[g,...pins].slice(0,5);
 $('coverageKpis').innerHTML=[['Source records',A.length],['Measured half-lives',D.meta.counts.turnover],['SRSF1-tested genes',D.meta.counts.srsf1],['Sequence chemistry',D.meta.counts.oxidation],['Developmental RNA',D.meta.counts.development],['ID conflicts held',D.meta.conflicts]].map(([k,v])=>'<div><strong>'+v.toLocaleString()+'</strong><span>'+E(k)+'</span></div>').join('');
 $('sourceCoverage').innerHTML=Object.entries(D.meta.counts).map(([k,v])=>'<div class="coverage-bar"><span>'+E(C.coverageNames[k])+'</span><span><b style="width:'+100*v/A.length+'%"></b></span><span>'+v+'/'+A.length+'</span></div>').join('');
 $('rank').value='turnoverPct';preset(0);
}
function preset(i){let p=presets[i];$('x').value=p[1];$('y').value=p[2];$('require').value=p[3];$('logx').checked=p[4];$('logy').checked=p[5];$('rank').value=p[1];page=0;render()}
function pin(x,notify=false){let g=Object.keys(D.genes).find(k=>k.toLowerCase()===String(x).trim().toLowerCase());if(!g){if(notify)$('pinSearch').setCustomValidity('Choose a gene symbol from the source list.'),$('pinSearch').reportValidity(),$('pinSearch').setCustomValidity('');return}if(!pins.includes(g)){if(pins.length>=6)pins.pop();pins.unshift(g)}$('pinSearch').value=g;render()}
function filters(){return C.filter(A,{cohort:$('cohort').value,loc:$('loc').value,require:$('require').value,query:$('query').value})}
function render(){filtered=filters();drawScatter();drawSummary();drawPins();drawReference();drawMatrix()}
const transform=(x,log)=>log?Math.log10(x):x;
function domain(vals,key,log){let lo=Math.min(...vals),hi=Math.max(...vals);if(!log&&key.endsWith('Pct')){lo=0;hi=100}else if(!log&&['srsf1Sig','k562Sig','hepg2Sig','brainE','brainS','harOverlap','se','extraJunctions'].includes(key))lo=0;if(lo===hi){lo-=.5;hi+=.5}let pad=(hi-lo)*.035;return [lo-pad,hi+pad]}
const colors={hit:'#ffb16e',tested:'#a79cf5',unknown:'#6b879f',original:'#6de2cc','eas-core':'#eab56c','eas-extended':'#d3a1f3',global:'#8ea9ff',context:'#9bafbb'};
function colorFor(z){const s=$('color').value;if(s==='srsf1')return z.metrics.srsf1Sig>0?colors.hit:z.coverage.srsf1?colors.tested:colors.unknown;if(s==='cohort')return colors[z.cohorts[0]]||colors.unknown;if(s==='turnoverPct')return C.finite(z.metrics.turnoverPct)?'hsl('+(190-150*z.metrics.turnoverPct/100)+' 67% 60%)':colors.unknown;let n=Object.values(z.details.loc||{}).filter(x=>x>0).length;return n?'hsl('+(205-19*n)+' 65% 62%)':colors.unknown}
function drawScatter(){
 const x=$('x').value,y=$('y').value,lx=$('logx').checked,ly=$('logy').checked,Z=C.eligible(filtered,x,y,lx,ly);
 $('axisNote').innerHTML='<b>'+E(label(x))+'</b>: '+E(C.metrics[x][2])+'<br><b>'+E(label(y))+'</b>: '+E(C.metrics[y][2]);
 $('plotStatus').textContent=Z.length+' complete x/y pairs / '+filtered.length+' filtered records · '+(filtered.length-Z.length)+' axis-missing / excluded';
 let svg=$('scatter');if(!Z.length){svg.innerHTML='<text x="400" y="220" text-anchor="middle" fill="#aebfd0">No complete record pairs. Relax filters or change axes.</text>';return}
 let [x0,x1]=domain(Z.map(([g,z])=>transform(z.metrics[x],lx)),x,lx),[y0,y1]=domain(Z.map(([g,z])=>transform(z.metrics[y],ly)),y,ly),L=86,T=25,W=680,H=355;
 const px=v=>L+(transform(v,lx)-x0)/(x1-x0)*W,py=v=>T+H-(transform(v,ly)-y0)/(y1-y0)*H;
 let h='<rect x="'+L+'" y="'+T+'" width="'+W+'" height="'+H+'" rx="7" fill="#112638" stroke="#38546e"/>';
 for(let i=0;i<=5;i++){let xx=L+W*i/5,yy=T+H-H*i/5,xt=x0+(x1-x0)*i/5,yt=y0+(y1-y0)*i/5;h+='<path d="M'+xx+' '+T+'V'+(T+H)+' M'+L+' '+yy+'H'+(L+W)+'" fill="none" stroke="#28455a" stroke-width=".7"/><text x="'+xx+'" y="'+(T+H+17)+'" text-anchor="middle" fill="#a7bdcf" font-size="10">'+E(fmt(lx?10**xt:xt,2))+'</text><text x="'+(L-7)+'" y="'+(yy+4)+'" text-anchor="end" fill="#a7bdcf" font-size="10">'+E(fmt(ly?10**yt:yt,2))+'</text>'}
 for(let [k,axis,log,min,max] of [[x,'x',lx,x0,x1],[y,'y',ly,y0,y1]]){
  for(let ref of C.metrics[k].slice(3)){if(log&&ref<=0)continue;let tv=transform(ref,log);if(tv<min||tv>max)continue;
   h+=axis==='x'?'<path d="M'+px(ref)+' '+T+'V'+(T+H)+'" stroke="#c0b89b" stroke-dasharray="5 5"/>' : '<path d="M'+L+' '+py(ref)+'H'+(L+W)+'" stroke="#c0b89b" stroke-dasharray="5 5"/>';
  }
 }
 if(x==='corticalHalfLife'&&y==='motorHalfLife'){let lo=Math.max(x0,y0),hi=Math.min(x1,y1);if(lx===ly&&lo<hi){let v=lx?10**lo:lo,w=lx?10**hi:hi;h+='<path d="M'+px(v)+' '+py(v)+'L'+px(w)+' '+py(w)+'" stroke="#7be7d3" stroke-dasharray="4 4"/>'}}
 let sorted=Z.slice().sort((a,b)=>+pins.includes(a[0])-+pins.includes(b[0]));
 for(let [g,z] of sorted){let a=z.metrics[x],b=z.metrics[y],sel=pins.includes(g);h+='<circle class="dot'+(sel?' selected':'')+'" tabindex="0" role="button" aria-label="'+E(g+': '+label(x)+' '+fmt(a)+', '+label(y)+' '+fmt(b))+'" data-g="'+E(g)+'" cx="'+px(a)+'" cy="'+py(b)+'" r="'+(sel?6:3.3)+'" fill="'+colorFor(z)+'"><title>'+E(g+' · '+fmt(a)+' / '+fmt(b))+'</title></circle>';if(sel)h+='<text pointer-events="none" x="'+(px(a)+7)+'" y="'+(py(b)-6)+'" font-size="10" fill="#e4f8ff">'+E(g)+'</text>'}
 h+='<text x="'+(L+W/2)+'" y="430" fill="#d0e2ef" text-anchor="middle" font-size="12">'+E(label(x)+' ('+C.metrics[x][1]+')')+'</text><text x="17" y="'+(T+H/2)+'" transform="rotate(-90 17 '+(T+H/2)+')" text-anchor="middle" fill="#d0e2ef" font-size="12">'+E(label(y)+' ('+C.metrics[y][1]+')')+'</text>';
 svg.innerHTML=h;svg.querySelectorAll('[data-g]').forEach(d=>{let g=d.dataset.g;d.onclick=()=>pin(g);d.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();pin(g)}};d.onpointerenter=()=>{$('hover').textContent=g+' · '+fmt(metric(g,x))+' '+C.metrics[x][1]+' / '+fmt(metric(g,y))+' '+C.metrics[y][1]}});
 const l=$('color').value,items=l==='srsf1'?[[colors.hit,'≥1 significant event'],[colors.tested,'Tested, no passing event'],[colors.unknown,'Untested / held']]:l==='cohort'?Object.entries(C.cohortNames).map(([k,v])=>[colors[k],v+' (first listed)']):l==='turnoverPct'?[['#68bfdf','Faster percentile'],['#efc275','Slower percentile'],[colors.unknown,'No measured match']]:[['#77b8e5','Fewer annotated compartment classes'],['#8cdd8b','More annotated classes'],[colors.unknown,'No annotation']];
 $('legend').innerHTML=items.map(([c,t])=>'<span class="legend-pill"><i class="swatch" style="background:'+c+'"></i>'+E(t)+'</span>').join('')+'<span class="legend-pill">Dashed lines = source reference cutoffs where defined</span>';
}
function drawPins(){
 const pairs=[['aaLength','Protein length',' aa'],['canonicalExons','Representative exons',''],['extraJunctions','Additional junctions',''],['halfLife','Mean neuronal half-life',' d'],['corticalHalfLife','Cortical half-life',' d'],['motorHalfLife','Motor half-life',' d'],['turnoverRate','First-order mean rate',' d⁻¹'],['sulfurPct','Sulfur chemistry','th percentile'],['srsf1Sig','SRSF1 passing events',''],['brainE','CNS cis-eGene tissues',''],['brainS','CNS cis-sGene tissues',''],['physicalCount','Physical complex records',''],['maxKnownCopies','Largest known protein copies',''],['mouseIdentity','Mouse ortholog identity','%'],['mouseOmega','Human–mouse pairwise ω','']];
 $('pins').innerHTML=pins.length?pins.map((g,i)=>{
  let z=D.genes[g],v=z.metrics,d=z.details;
  let flags=z.held.length||z.proteinMismatch?'<div class="hold">Identifier mismatch held: '+E([...z.held,...(z.proteinMismatch?['protein accession']:[])].join(', '))+'. '+E(Object.entries(z.ids).map(([k,id])=>k+' '+id).join(' · '))+'</div>':'';
  let s=pairs.map(([k,t,suffix])=>'<div class="statline"><span>'+E(t)+'</span><b>'+E(C.finite(v[k])?(k==='srsf1Sig'?v[k]+' / '+v.srsf1Tested:fmt(v[k],k.includes('Omega')||k.includes('Rate')?3:2)+suffix):'—')+'</b></div>').join('');
  let tf=d.tf?.filter(t=>t.activationRefs).map(t=>t.tf).join(', '),loc=Object.entries(d.loc||{}).filter(([k,n])=>n>0).map(([k,n])=>C.locNames[k]).join(', ');
  let source=(d.originalEvidence||[]).join(', ');let tests=(d.globalTests||[]).map(p=>p.toExponential(2)).join(', ');
  return '<article class="pin-card" style="border-top:4px solid '+pal[i]+'"><h3>'+E(g)+'<button data-drop="'+E(g)+'" aria-label="Remove '+E(g)+'">×</button></h3><p class="pin-name">'+E(z.name)+' · '+E(z.accession||'no reviewed accession')+'</p>'+z.cohorts.map(c=>'<span class="badge">'+E(C.cohortNames[c])+'</span>').join('')+flags+s+'<details><summary>Biological and source details</summary><p>'+E(d.function||'No protein function match.')+'</p><p><b>Localization:</b> '+E(loc||'No matched location class')+'</p><p><b>TF activation references:</b> '+E(tf||'No direction-supported mapped TF record')+'</p><p><b>Pathway modules:</b> '+E(d.modules.join(' · ')||'No original module assignment')+'</p><p><b>Original study evidence:</b> '+E(source||'Not an original study record')+'<br><b>Davies gene-test p:</b> '+E(tests||'No row')+'</p>'+d.easDirect.map(t=>'<p><b>'+E(t.study)+'</b> '+E(t.phenotype)+' · '+E(t.type)+' p='+E(t.p.toExponential(2))+'</p>').join('')+d.easLead.map(t=>'<p>Reported lead '+E(t.snp)+' · '+E(t.study)+' · '+E(t.phenotype)+'; source relation not causal.</p>').join('')+'</details><div class="linkgrid">'+chip('protein-workbench',g,'3D & turnover')+chip('architecture',g,'Exons & TF')+chip('regulation',g,'QTL / SE')+chip('evolution',g,'Orthologs')+chip('cognition',g,'Study & RNA')+chip('mechanism',g,'Cognitive mechanism')+chip('gallery',g,'3D gallery')+chip('complexes',g,'Assemblies')+'</div></article>'
 }).join(''):'<p class="quiet">Pin up to six genes by clicking a plot point or entering a symbol.</p>';
 $('pins').querySelectorAll('[data-drop]').forEach(b=>b.onclick=()=>{pins=pins.filter(g=>g!==b.dataset.drop);render()});
 drawHeat();drawLoc();drawDevelopment();drawPathMap();
}
function drawHeat(){
 const ks=['lengthPct','junctionPct','transcriptPct','turnoverPct','sulfurPct','trpPct'];
 $('heatmap').innerHTML=pins.length?'<div class="heat-scroll"><table><thead><tr><th>Reference axis</th>'+pins.map(g=>'<th>'+E(g)+'</th>').join('')+'</tr></thead><tbody>'+ks.map(k=>'<tr><td>'+E(label(k).replace(' percentile',''))+'</td>'+pins.map(g=>{let v=metric(g,k);return '<td style="background:'+(C.finite(v)?'hsl('+(211-155*v/100)+' 48% '+(20+16*v/100)+'%)':'#27323d')+'">'+E(C.finite(v)?fmt(v,1):'—')+'</td>'}).join('')+'</tr>').join('')+'</tbody></table></div>':'<p class="quiet">No pinned records.</p>'
}
function drawLoc(){
 drawLocationMap();const ref=D.meta.locationBackground.reviewedHuman;
 $('locationCompare').innerHTML=pins.length?'<div class="heat-scroll"><table><thead><tr><th>Compartment</th><th>Human<br>reference</th>'+pins.map(g=>'<th>'+E(g)+'</th>').join('')+'</tr></thead><tbody>'+Object.entries(C.locNames).map(([k,v])=>'<tr><td>'+E(v)+'</td><td>'+fmt(100*ref.counts[k]/ref.annotated,1)+'%</td>'+pins.map(g=>{let d=D.genes[g].details;let n=d.loc?.[k];return '<td style="background:'+(n>0?'#205a58':'#202e3b')+'">'+E(d.locTerms?String(n||0):'—')+'</td>'}).join('')+'</tr>').join('')+'</tbody></table></div>':'<p class="quiet">No pinned records.</p>'
}
function drawDevelopment(){
 let k=$('region').value, series=pins.map((g,i)=>({g,c:pal[i],a:D.genes[g].details.development?.[k]||[]})),vals=series.flatMap(s=>s.a.flatMap(r=>r?[r[0],r[1],r[2]].filter(C.finite):[]));
 if(!vals.length){$('developmentPlot').innerHTML='<p class="quiet">No matched BrainSpan regional profile for these pins.</p>';return}
 let hi=Math.max(...vals,1),L=52,T=22,W=650,H=184,px=i=>L+W*i/9,py=v=>T+H*(1-v/hi);
 let h='<svg viewBox="0 0 735 263" role="img" aria-label="Developmental brain RNA profiles"><rect x="'+L+'" y="'+T+'" width="'+W+'" height="'+H+'" fill="#142b3d" stroke="#35536b"/>';
 for(let i=0;i<=4;i++){let v=hi*i/4,y=py(v);h+='<path d="M'+L+' '+y+'H'+(L+W)+'" stroke="#395568"/><text x="'+(L-6)+'" y="'+(y+4)+'" font-size="10" text-anchor="end" fill="#abbed0">'+E(fmt(v,1))+'</text>'}
 D.meta.stages.forEach((s,i)=>{h+='<text x="'+px(i)+'" y="222" text-anchor="middle" fill="#a7bdcf" font-size="8.8">'+E(s.label)+'</text>'});
 for(let s of series){let prior=null;s.a.forEach((r,i)=>{if(!r||!C.finite(r[0])){prior=null;return}let x=px(i),y=py(r[0]);if(C.finite(r[1])&&C.finite(r[2]))h+='<path d="M'+x+' '+py(r[1])+'V'+py(r[2])+'" stroke="'+s.c+'" stroke-width="2" opacity=".4"/>';if(prior)h+='<path d="M'+prior[0]+' '+prior[1]+'L'+x+' '+y+'" stroke="'+s.c+'" stroke-width="2" fill="none"/>';h+='<circle cx="'+x+'" cy="'+y+'" r="4" fill="'+s.c+'"><title>'+E(s.g+' · '+D.meta.stages[i].label+': '+fmt(r[0],2)+' RPKM, '+r[3]+' donors')+'</title></circle>';prior=[x,y]})}
 h+='<text x="12" y="115" fill="#bdd0df" font-size="10" transform="rotate(-90 12 115)">RPKM</text></svg><div>'+series.map(s=>'<span class="legend-pill"><i class="swatch" style="background:'+s.c+'"></i>'+E(s.g)+(s.a.length?'':' · unavailable')+'</span>').join('')+'</div>';
 $('developmentPlot').innerHTML=h;
}
function drawMatrix(){
 let sorted=C.rank(filtered,$('rank').value,$('direction').value),pages=Math.max(1,Math.ceil(sorted.length/npage));page=Math.min(page,pages-1);
 let cov=Object.entries(C.coverageNames);
 $('matrixCount').textContent=sorted.length+' matching source records; missing values rank last.';
 $('matrix').innerHTML='<thead><tr><th>Gene / pin</th><th>'+E(label($('rank').value))+'</th><th>Study lanes</th>'+cov.map(([k,v])=>'<th title="'+E(v)+'">'+E(v)+'</th>').join('')+'<th>ID holds</th></tr></thead><tbody>'+sorted.slice(page*npage,(page+1)*npage).map(([g,z])=>'<tr><td><button data-add="'+E(g)+'">'+E(g)+(pins.includes(g)?' ✓':' +')+'</button></td><td>'+E(fmt(z.metrics[$('rank').value],3))+'</td><td>'+E(z.cohorts.map(k=>C.cohortNames[k]).join(' / '))+'</td>'+cov.map(([k,v])=>'<td class="'+(z.coverage[k]?'yes':'no')+'" title="'+E(v+(z.coverage[k]?' matched':' unavailable or held'))+'">'+(z.coverage[k]?'●':'—')+'</td>').join('')+'<td title="'+E(z.held.join(', '))+'">'+(z.held.length||z.proteinMismatch?'⚠':'—')+'</td></tr>').join('')+'</tbody>';
 $('matrix').querySelectorAll('[data-add]').forEach(b=>b.onclick=()=>pin(b.dataset.add));$('page').textContent='Page '+(page+1)+' / '+pages;$('prev').disabled=page===0;$('next').disabled=page>=pages-1;
}
function download(rows,name){let blob=new Blob([C.csv(rows)],{type:'text/csv;charset=utf-8'}),url=URL.createObjectURL(blob),a=document.createElement('a');a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),500)}
fetch('comparison-data.json').then(r=>{if(!r.ok)throw Error(r.status);return r.json()}).then(x=>{D=x;init()}).catch(e=>{$('coverageKpis').textContent='Unable to read atlas evidence: '+e.message});

function drawSummary(){
 const t=filtered.filter(([g,z])=>z.coverage.turnover),s=filtered.filter(([g,z])=>z.coverage.srsf1), hits=s.filter(([g,z])=>z.metrics.srsf1Sig>0), intersection=C.filter(filtered,{require:'slowRich'}), full=C.filter(filtered,{require:'all'});
 const cards=[['Measured half-life median',t.length?fmt(C.percentile(t.map(([g,z])=>z.metrics.halfLife),.5))+' d':'—',t.length+' measured / '+filtered.length+' filtered'],['SRSF1 passing ≥1',hits.length+' / '+s.length,'Only tested records; two cell lines'],['Slow + sulfur-rich',intersection.length,'≥90th turnover and ≥75th sulfur composition'],['All nine layers',full.length,'Matched source coverage, not a risk score']];
 $('cohortSummary').innerHTML=cards.map(([k,v,n])=>'<div><strong>'+E(v)+'</strong><span>'+E(k)+'</span><small class="quiet">'+E(n)+'</small></div>').join('');
}
function drawLocationMap(){
 const coords={nucleus:[170,105],soma:[115,170],mito:[208,181],er:[153,141],membrane:[241,124],dendrite:[50,58],axon:[340,218],endo:[194,94],outside:[338,45]};
 let h='<svg viewBox="0 0 405 257" aria-label="Pinned protein localization schematic; select a compartment to filter" role="img"><defs><radialGradient id="somaGradient"><stop stop-color="#375d70"/><stop offset="1" stop-color="#1b3449"/></radialGradient></defs><g fill="none" stroke="#527a94" stroke-width="5" stroke-linecap="round"><path d="M110 115Q65 101 20 40 M103 133Q65 145 14 132 M125 180Q80 211 30 230 M205 195Q257 220 312 217T402 231 M183 89Q203 43 250 25 M206 107Q250 65 293 83"/></g><ellipse cx="165" cy="144" rx="79" ry="65" fill="url(#somaGradient)" stroke="#7c9ead"/><circle cx="170" cy="105" r="21" fill="#263b55" stroke="#86a6b8"/><path d="M125 145Q149 129 177 142M126 151Q148 142 178 151" stroke="#7ca2aa" fill="none"/><ellipse cx="208" cy="181" rx="19" ry="8" transform="rotate(-24 208 181)" fill="#6c6378" stroke="#b1a4bd"/>';
 for(let [k,[x,y]] of Object.entries(coords)){
  let hits=pins.map((g,i)=>({g,i})).filter(({g})=>D.genes[g].details.loc?.[k]>0);
  let chosen=$('loc').value===k;h+='<g tabindex="0" role="button" data-loc="'+k+'" class="loc-node" aria-label="Filter '+E(C.locNames[k])+'"><circle cx="'+x+'" cy="'+y+'" r="11" stroke="'+(chosen?'#fff':'#7393a5')+'" stroke-width="'+(chosen?2:1)+'" fill="#152c42"/>';
  hits.forEach(({g,i},j)=>{let a=j*2*Math.PI/Math.max(hits.length,1);h+='<circle cx="'+(x+(hits.length===1?0:6*Math.cos(a)))+'" cy="'+(y+(hits.length===1?0:6*Math.sin(a)))+'" r="3.8" fill="'+pal[i]+'"><title>'+E(g+' · '+C.locNames[k])+'</title></circle>'});
  h+='<title>'+E(C.locNames[k]+': '+(hits.map(t=>t.g).join(', ')||'no pinned annotation'))+'</title></g>';
 }
 $('locationMap').innerHTML=h+'</svg><div class="quiet small">Colored points indicate pinned proteins; click a compartment to filter the landscape.</div>';
 $('locationMap').querySelectorAll('[data-loc]').forEach(n=>{let f=()=>{$('loc').value=$('loc').value===n.dataset.loc?'all':n.dataset.loc;page=0;render()};n.onclick=f;n.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();f()}}});
}

let reference=null,referenceLoading=false,referenceError=null;
async function loadReference(){
 if(reference||referenceLoading)return;referenceLoading=true;
 try{let r=await fetch('protein-reference-data.json');if(!r.ok)throw Error(r.status);reference=await r.json();reference.byAcc=new Map(reference.rows.map(a=>[a[0],a]));drawReference()}catch(e){referenceError=e.message;drawReference()}finally{referenceLoading=false}
}
function drawReference(){
 if(!reference){$('refStatus').textContent=referenceError?'Reference retrieval unavailable: '+referenceError:'Loading reviewed human reference…';return}
 let key=$('refMetric').value,opts={ratio:Number($('refRatio').value),location:$('refLocation').value,exclude:$('refExclude').checked}, rows=pins.map((g,i)=>{let z=D.genes[g],target=reference.byAcc.get(z.accession),hold=z.proteinMismatch||z.held.includes('workbench');return {g,c:pal[i],s:target&&!hold?ReferenceCore.summarize(reference.rows,target,key,opts):{x:null,n:0,eligible:0,p:null}}});
 $('refStatus').textContent=reference.rows.length.toLocaleString()+' reviewed accessions · '+reference.rows.filter(z=>z[7]!==null).length.toLocaleString()+' unique measured mean half-lives · '+(opts.exclude?'Atlas accessions excluded from the comparator pool.':'Atlas accessions allowed except selected target.');
 let hi=Math.max(...rows.flatMap(a=>[a.s.q90,a.s.x].filter(C.finite)),1),L=94,W=650,H=53;
 let h='<svg viewBox="0 0 765 '+Math.max(85,rows.length*H+30)+'" role="img" aria-label="Length and compartment matched reference distributions">';const px=x=>L+W*x/hi;
 for(let i=0;i<=5;i++){let x=hi*i/5;h+='<path d="M'+px(x)+' 15V'+(20+rows.length*H)+'" stroke="#2b455a"/><text x="'+px(x)+'" y="12" fill="#a9bdcf" text-anchor="middle" font-size="10">'+E(fmt(x,2))+'</text>'}
 for(let [i,{g,c,s}] of rows.entries()){let y=35+i*H;h+='<text x="8" y="'+(y+4)+'" fill="'+c+'" font-size="12">'+E(g)+'</text>';
  if(C.finite(s.q50)){h+='<path d="M'+px(s.q10)+' '+y+'H'+px(s.q90)+'" stroke="#b7cbd7" stroke-width="2"/><rect x="'+px(s.q25)+'" y="'+(y-8)+'" width="'+Math.max(1,px(s.q75)-px(s.q25))+'" height="16" rx="3" fill="#2b5b76"/><path d="M'+px(s.q50)+' '+(y-9)+'V'+(y+9)+'" stroke="#c5dce7" stroke-width="2"/>'}
  if(C.finite(s.x))h+='<circle cx="'+px(s.x)+'" cy="'+y+'" r="6" stroke="#fff" fill="'+c+'"><title>'+E(g+' = '+fmt(s.x)+', reference median '+fmt(s.q50))+'</title></circle>';
  h+='<text x="'+L+'" y="'+(y+23)+'" fill="#a7bcce" font-size="10">n='+s.n.toLocaleString()+' · '+(s.p===null?'percentile held':fmt(s.p,1)+'th matched percentile')+'</text>';
 }$('refPlot').innerHTML=h+'</svg>';
 $('refTable').innerHTML='<thead><tr><th>Protein</th><th>Selected value</th><th>Eligible matches</th><th>Measured / available</th><th>10th</th><th>25th</th><th>Median</th><th>75th</th><th>90th</th><th>Matched percentile</th></tr></thead><tbody>'+rows.map(({g,s})=>'<tr><td>'+E(g)+'</td><td>'+fmt(s.x,3)+'</td><td>'+s.eligible+'</td><td>'+s.n+'</td>'+['q10','q25','q50','q75','q90','p'].map(k=>'<td>'+fmt(s[k],2)+'</td>').join('')+'</tr>').join('')+'</tbody>';
 drawReferenceCohort(key,opts);
}

function drawReferenceCohort(k,opts){
 const unique=new Map();for(let [g,z] of filtered){let r=reference.byAcc.get(z.accession);if(r&&!z.proteinMismatch&&!z.held.includes('workbench'))unique.set(r[0],r)}
 let cohort=[...unique.values()],bg=reference.rows.filter(r=>!opts.exclude||!r[6]),f=ReferenceCore.accessors[k],ca=cohort.map(f).filter(C.finite),ba=bg.map(f).filter(C.finite);
 let hi=Math.max(...ca,...ba,1),nb=20,L=45,W=560,H=170,T=15,bin=vs=>{let a=Array(nb).fill(0);for(const v of vs)a[Math.min(nb-1,Math.floor(v/hi*nb))]++;return a.map(x=>vs.length?x/vs.length:0)},cb=bin(ca),bb=bin(ba),top=Math.max(...cb,...bb,.01),px=x=>L+W*x/hi,py=x=>T+H-H*x/top;
 let h='<svg viewBox="0 0 630 230" role="img" aria-label="Filtered source cohort versus reviewed human protein distribution">';
 for(let i=0;i<=4;i++){let y=py(top*i/4);h+='<path d="M'+L+' '+y+'H'+(L+W)+'" stroke="#304a5d"/><text x="'+(L-6)+'" y="'+(y+4)+'" text-anchor="end" fill="#a8bdce" font-size="10">'+fmt(100*top*i/4,1)+'%</text><text x="'+px(hi*i/4)+'" y="205" text-anchor="middle" fill="#a8bdce" font-size="10">'+fmt(hi*i/4,2)+'</text>'}
 for(let i=0;i<nb;i++){let x=L+W*i/nb,w=W/nb;h+='<rect x="'+(x+1)+'" y="'+py(bb[i])+'" width="'+(w-2)+'" height="'+Math.max(0,T+H-py(bb[i]))+'" fill="#7699bd" opacity=".7"/><rect x="'+(x+w*.24)+'" y="'+py(cb[i])+'" width="'+(w*.52)+'" height="'+Math.max(0,T+H-py(cb[i]))+'" fill="#8de4c6" opacity=".9"/>'}
 $('refCohortPlot').innerHTML=h+'</svg><p class="quiet small"><span style="color:#8de4c6">● Filtered source n='+ca.length+' · median '+fmt(ReferenceCore.quantile(ca,.5),2)+'</span> · <span style="color:#9bbadc">● Reference n='+ba.length.toLocaleString()+' · median '+fmt(ReferenceCore.quantile(ba,.5),2)+'</span></p>';
 let c=cohort.filter(r=>r[5]),b=bg.filter(r=>r[5]);$('refLocCohort').innerHTML='<div class="quiet small">Annotated unique accessions: '+c.length+'/'+cohort.length+' filtered · '+b.length.toLocaleString()+'/'+bg.length.toLocaleString()+' reference</div>'+Object.entries(C.locNames).map(([key,label],i)=>{let x=c.length?100*c.filter(r=>(r[4]&(1<<i))!==0).length/c.length:null,y=b.length?100*b.filter(r=>(r[4]&(1<<i))!==0).length/b.length:null;return '<div class="loc-pair"><span>'+E(label)+'</span><div><i style="width:'+(x||0)+'%;background:#8de4c6"></i><i style="width:'+(y||0)+'%;background:#7699bd"></i></div><small>'+fmt(x,1)+'% / '+fmt(y,1)+'%</small></div>'}).join('');
}

function drawPathMap(){
 const all=new Map(),selected=new Map();for(let [g,z] of A){for(let t of z.details.reactome||[]){if(!all.has(t.id))all.set(t.id,new Set());all.get(t.id).add(z.accession||g)}}
 pins.forEach((g,i)=>{for(let t of D.genes[g].details.reactome||[]){if(!selected.has(t.id))selected.set(t.id,{...t,genes:[]});selected.get(t.id).genes.push({g,i})}});
 let n=+$('pathMin').value,rows=[...selected.values()].filter(t=>t.genes.length>=n).sort((a,b)=>b.genes.length-a.genes.length||all.get(a.id).size-all.get(b.id).size||a.name.localeCompare(b.name)).slice(0,12);
 if(!rows.length){$('pathMap').innerHTML='<p class="quiet">No pathways meet this pinned-membership threshold. Try all memberships or pin other proteins.</p>';$('pathDetails').innerHTML='';return}
 let H=Math.max(175,rows.length*34+35),left=85,right=310;
 let h='<svg viewBox="0 0 720 '+H+'" role="img" aria-label="Pinned genes linked to shared Reactome pathways">';
 pins.forEach((g,i)=>{let y=18+(H-36)*(i+.5)/Math.max(1,pins.length);h+='<text x="8" y="'+(y+4)+'" fill="'+pal[i]+'" font-size="11">'+E(g)+'</text><circle cx="'+left+'" cy="'+y+'" r="5" fill="'+pal[i]+'"/>'});
 rows.forEach((t,j)=>{let y=22+j*34;t.genes.forEach(({g,i})=>{let yy=18+(H-36)*(i+.5)/Math.max(1,pins.length);h+='<path d="M'+left+' '+yy+' C180 '+yy+' 221 '+y+' '+right+' '+y+'" fill="none" stroke="'+pal[i]+'" stroke-opacity=".65" stroke-width="1.6"/>'});h+='<g data-path="'+E(t.id)+'" tabindex="0" role="button" class="path-node"><circle cx="'+right+'" cy="'+y+'" r="5" fill="#a0d9eb"/><text x="'+(right+13)+'" y="'+(y+4)+'" font-size="10.6" fill="#c9e2ed">'+E(t.name.length>57?t.name.slice(0,54)+'…':t.name)+' · '+t.genes.length+'</text><title>'+E(t.name+' · '+all.get(t.id).size+' exact atlas accessions')+'</title></g>'});
 $('pathMap').innerHTML=h+'</svg>';
 const choose=id=>{let t=selected.get(id),members=A.filter(([g,z])=>z.details.reactome?.some(a=>a.id===id));$('pathDetails').innerHTML='<p><b><a href="https://reactome.org/content/detail/'+E(id)+'">'+E(t.name)+' ↗</a></b> · '+t.genes.length+' pinned genes · '+all.get(id).size+' distinct atlas protein accessions</p><div class="linkgrid">'+members.slice(0,40).map(([g,z])=>'<button data-path-pin="'+E(g)+'">'+E(g)+'</button>').join('')+(members.length>40?'<span class="quiet">+'+(members.length-40)+' more source records</span>':'')+'</div>';$('pathDetails').querySelectorAll('[data-path-pin]').forEach(b=>b.onclick=()=>pin(b.dataset.pathPin))};
 $('pathMap').querySelectorAll('[data-path]').forEach(x=>{x.onclick=()=>choose(x.dataset.path);x.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();choose(x.dataset.path)}}});choose(rows[0].id);
}
