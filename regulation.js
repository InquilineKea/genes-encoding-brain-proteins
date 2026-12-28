const $=id=>document.getElementById(id);
const esc=v=>String(v??'—').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt=v=>v==null||v===''?'—':Number.isFinite(+v)?(+v===0?'0':Math.abs(+v)<.001?(+v).toExponential(2):(+v).toPrecision(3)):esc(v);
const number=v=>Number(v).toLocaleString('en-US');
const title=t=>t.replace(/^Brain_/,'').replace(/_/g,' ');
const short={
 Brain_Amygdala:'Amyg',Brain_Anterior_cingulate_cortex_BA24:'ACC',Brain_Caudate_basal_ganglia:'Caud',Brain_Cerebellar_Hemisphere:'CerH',Brain_Cerebellum:'Cereb',Brain_Cortex:'Ctx',Brain_Frontal_Cortex_BA9:'BA9',Brain_Hippocampus:'Hipp',Brain_Hypothalamus:'Hypo',Brain_Nucleus_accumbens_basal_ganglia:'NAc',Brain_Putamen_basal_ganglia:'Put', 'Brain_Spinal_cord_cervical_c-1':'Spinal',Brain_Substantia_nigra:'SN',Whole_Blood:'Blood'
};
const labels={transcript_overlap:'Transcript overlap',nearest_tss:'Nearest TSS',tss_within_50kb:'TSS within 50 kb'};
const has=(g,key)=>Object.keys(g[key]??{}).length>0;
const bins=g=>[g.cohort,...(g.cohorts??[])];
const cohorts=(g,k)=>k==='all'||(k==='base'?bins(g).some(x=>x==='study'||x==='context'):bins(g).includes(k));
const tmin=(g,k,t)=>Math.min(...(g[k][t]??[]).map(r=>r.qValue));
const strength=q=>Number.isFinite(q)?Math.min(35,-Math.log10(Math.max(q,1e-35))):0;
let data,rows,experiments,cohortRows,visibleRows,current,selectedTissue='Brain_Cortex',page=0,regionID=null;
function option(v,label){return '<option value="'+esc(v)+'">'+esc(label)+'</option>'}
function link(h,t){return '<a href="'+esc(h)+'" target="_blank" rel="noopener">'+esc(t)+'</a>'}
function table(head,body){return '<div class="table-scroll"><table><thead><tr>'+head.map(v=>'<th>'+esc(v)+'</th>').join('')+'</tr></thead><tbody>'+body.map(a=>'<tr>'+a.map(v=>'<td>'+v+'</td>').join('')+'</tr>').join('')+'</tbody></table></div>'}
function metric(key,value,desc,color=''){return '<div class="card"><small>'+esc(key)+'</small><strong style="color:'+color+'">'+number(value)+'</strong><small>'+esc(desc)+'</small></div>'}
function selectGene(g,resetSE=true){current=g;$('gene').value=g.symbol;regionID=null;if(resetSE){$('seTissue').value='any';$('method').value='any'}renderDetail();renderMatrix()}
function renderCohort(){
 const key=$('cohort').value;
 cohortRows=rows.filter(g=>cohorts(g,key));const q=$('search').value.trim().toLowerCase(),f=$('filter').value;
 visibleRows=cohortRows.filter(g=>(!q||g.symbol.toLowerCase().includes(q)||(g.currentSymbol??'').toLowerCase().includes(q))&&({any:true,e:has(g,'cisE'),s:has(g,'cisS'),se:g.se.length,trans:g.transE.length+g.transS.length,unmapped:!g.ensembl}[f]));
 visibleRows.sort((a,b)=>Object.keys(b.cisE).length+Object.keys(b.cisS).length-Object.keys(a.cisE).length-Object.keys(a.cisS).length||a.symbol.localeCompare(b.symbol));
 $('stats').innerHTML=metric('Mapped genes',cohortRows.filter(g=>g.ensembl).length,'of '+number(cohortRows.length)+' selected names')+metric('cis eGenes',cohortRows.filter(g=>has(g,'cisE')).length,'≥1 of 14 tissues','var(--e)')+metric('cis sGenes',cohortRows.filter(g=>has(g,'cisS')).length,'≥1 of 14 tissues','var(--s)')+metric('SE-linked genes',cohortRows.filter(g=>g.se.length).length,'13 selected experiments','var(--se)')+metric('Reported trans genes',cohortRows.filter(g=>g.transE.length||g.transS.length).length,'all v8 tissues','var(--trans)');
 $('gene').innerHTML=cohortRows.slice().sort((a,b)=>a.symbol.localeCompare(b.symbol)).map(g=>option(g.symbol,g.symbol+(g.ensembl?'':' · unmapped'))).join('');
 if(!current||!cohortRows.includes(current))current=visibleRows[0]??cohortRows[0];else if(visibleRows.length&&q&&!visibleRows.includes(current))current=visibleRows[0];
 if(current)$('gene').value=current.symbol;page=0;regionID=null;renderMatrix();renderDetail();renderTransCohort();
}
function renderMatrix(){
 const pageSize=32;const maxPage=Math.max(0,Math.ceil(visibleRows.length/pageSize)-1);page=Math.min(maxPage,Math.max(0,page));
 $('matrix').innerHTML='<thead><tr><th>Gene</th>'+data.tissues.map(t=>'<th title="'+esc(title(t))+'">'+esc(short[t])+'</th>').join('')+'<th title="Super-enhancer source-region count">SE</th></tr></thead><tbody>'+visibleRows.slice(page*pageSize,(page+1)*pageSize).map(g=>'<tr class="'+(g===current?'selected':'')+'"><td><button class="geneLink" data-gene="'+esc(g.symbol)+'">'+esc(g.symbol)+'</button></td>'+data.tissues.map(t=>{
 const e=!!g.cisE[t],s=!!g.cisS[t],state=!g.ensembl?'missing':e&&s?'both':e?'e':s?'s':'none',token={missing:'?',both:'ES',e:'E',s:'S',none:'–'}[state];
 const tip=g.symbol+' • '+title(t)+ (e?' • eGene q = '+fmt(tmin(g,'cisE',t)):'')+(s?' • sGene q = '+fmt(tmin(g,'cisS',t)):'')+ (!e&&!s?' • '+(g.ensembl?'not in significant lists':'unmapped'):'');
 return '<td><button class="mapcell '+state+(g===current&&t===selectedTissue?' active':'')+'" data-gene="'+esc(g.symbol)+'" data-tissue="'+esc(t)+'" title="'+esc(tip)+'" aria-label="'+esc(tip)+'">'+token+'</button></td>'}).join('')+'<td>'+new Set(g.se.map(x=>x.identifier)).size+'</td></tr>').join('')+'</tbody>';
 $('page').textContent=visibleRows.length?number(page*pageSize+1)+'–'+number(Math.min((page+1)*pageSize,visibleRows.length))+' of '+number(visibleRows.length):'No matching genes';
 $('prev').disabled=page===0;$('next').disabled=page===maxPage;
}
function detailQ(){
 const g=current,t=selectedTissue;if(!g)return;
 $('tissue').value=t;$('tissueTitle').textContent=title(t)+' · selected tissue';
 const source=(k)=>link(data.gtex.api+'/association/'+k+'?datasetId=gtex_v10&tissueSiteDetailId='+encodeURIComponent(t)+'&itemsPerPage=20000&page=0','Source '+k+' list');
 const es=g.cisE[t]??[],ss=g.cisS[t]??[];
 $('qdetail').innerHTML='<div class="detail"><b style="color:var(--e)">cis eGene</b>'+ (es.length?es.map(r=>'<p>Gene ID <code>'+esc(r.gencodeId)+'</code><br>q '+fmt(r.qValue)+' · lead nominal p '+fmt(r.pValue)+'<br>log₂ allelic fold change '+fmt(r.log2AllelicFoldChange)+'</p>').join(''):'<p>'+(g.ensembl?'No record in significant list.':'Unmapped; not evaluated.')+'</p>')+source('egene')+'</div><div class="detail"><b style="color:var(--s)">cis sGene</b>'+ (ss.length?ss.map(r=>'<p>Gene ID <code>'+esc(r.gencodeId)+'</code><br>q '+fmt(r.qValue)+' · lead nominal p '+fmt(r.pValue)+'<br>Phenotype count '+fmt(r.nPhenotypes)+'<br><code>'+esc(r.phenotypeId)+'</code></p>').join(''):'<p>'+(g.ensembl?'No record in significant list.':'Unmapped; not evaluated.')+'</p>')+source('sgene')+'</div>';
}
function renderDetail(){
 const g=current;if(!g)return;
 $('geneTitle').innerHTML='<p class="eyebrow">Selected gene • '+bins(g).map(esc).join(' / ')+'</p><h2>'+esc(g.symbol)+' '+(g.currentSymbol&&g.currentSymbol!==g.symbol?' · '+esc(g.currentSymbol):'')+'</h2><p>'+ (g.ensembl?link('https://www.ensembl.org/Homo_sapiens/Gene/Summary?g='+g.ensembl,g.ensembl)+' · '+link('https://gtexportal.org/home/gene/'+g.ensembl,'GTEx gene profile') :'Stable gene ID unresolved; source records cannot safely be assigned.')+' · '+link('comparison.html?gene='+encodeURIComponent(g.symbol),'Compare evidence ↗')+'</p>';
 const top=Math.max(1,...data.tissues.flatMap(t=>['cisE','cisS'].map(k=>strength(tmin(g,k,t)))));
 $('qchart').innerHTML=data.tissues.map(t=>{const e=strength(tmin(g,'cisE',t)),s=strength(tmin(g,'cisS',t));return '<div class="qrow"><button data-tissue="'+esc(t)+'" title="'+esc(title(t))+'">'+esc(title(t))+'</button><div class="qbar" title="−log10(q): E '+fmt(e)+', S '+fmt(s)+'"><i style="width:'+e/top*100+'%"></i><i style="width:'+s/top*100+'%"></i></div><span>'+ (Math.max(e,s)?fmt(Math.max(e,s)):'—')+'</span></div>'}).join('')+'<p>Range 0–'+fmt(top)+' (capped at 35 for display); teal = expression, violet = splice. Exact q values at right.</p>';
 detailQ();renderSE();renderTrans();
}
function regionDetails(id){
 regionID=id;let r=data.superEnhancer.regions[id];if(!r)return;
 const x=experiments[r.experiment],assoc=current.se.filter(a=>a.identifier===id);
 $('seDetail').innerHTML='<b>'+esc(id)+'</b> · '+esc(x.tissue)+' · '+esc(r.chromosome)+':'+number(r.start)+'–'+number(r.end)+' (GRCh38)<p>Span '+number(r.length_bp)+' bp · ROSE rank '+fmt(r.rank)+' · score '+fmt(r.score)+' · constituent peaks '+fmt(r.n_constituents)+'</p><div>'+assoc.map(a=>'<span class="chip">'+esc(labels[a.method]??a.method)+' · '+esc(a.relation)+'</span>').join('')+'</div><p>Experiment '+esc(x.id)+' · '+link('https://www.encodeproject.org/experiments/'+x.caseAccession+'/',x.caseAccession)+' · caller '+esc(x.caller?.caller)+' · '+esc(x.source)+'<br>'+link('https://dbsuper.khanlab.bio/api/super-enhancers/'+id+'/', 'Exact database region record')+'</p>';
 document.querySelectorAll('[data-region]').forEach(b=>b.classList.toggle('active',b.dataset.region===id));
}
function renderSE(){
 const g=current;if(!g)return;
 const se=data.superEnhancer,st=$('seTissue').value,method=$('method').value;
 $('seTissues').innerHTML=Object.keys(se.eligibleByTissue).sort().map(t=>{let n=new Set(g.se.filter(a=>experiments[se.regions[a.identifier].experiment].tissue===t).map(a=>a.identifier)).size;const denom=se.experiments.filter(x=>x.tissue===t).length;
 return '<button data-se-tissue="'+esc(t)+'" class="'+(st===t?'active':'')+'"><strong>'+n+'</strong>'+esc(t)+'<br>'+denom+' selected assay(s)</button>'}).join('');
 const assoc=g.se.filter(a=>(method==='any'||method===a.method)&&(st==='any'||experiments[se.regions[a.identifier].experiment].tissue===st));
 const ids=[...new Set(assoc.map(a=>a.identifier))],regions=ids.map(id=>se.regions[id]);
 if(!regions.length){$('sePlot').innerHTML='<p> '+(g.ensembl?'No genomic association returned in this selected panel/filter. This does not exclude regulation elsewhere.':'Unmapped; no interval assignment attempted.')+'</p>';$('seDetail').innerHTML='Select an interval to inspect its source.';return;}
 const chromosomes=[...new Set(regions.map(r=>r.chromosome))];
 $('sePlot').innerHTML='<p>'+number(ids.length)+' distinct super-enhancer region(s) · '+number(assoc.length)+' association record(s). Scale is true genomic span within each chromosome panel.</p>'+chromosomes.map(ch=>{
 const rs=regions.filter(r=>r.chromosome===ch).sort((a,b)=>a.start-b.start||a.experiment.localeCompare(b.experiment));
 const lo=Math.min(...rs.map(r=>r.start)),hi=Math.max(...rs.map(r=>r.end)),span=Math.max(1,hi-lo);
 return '<h3>'+esc(ch)+' · '+number(span)+' bp window</h3><div class="axis"><span>'+number(lo)+'</span><span>'+number(hi)+'</span></div>'+rs.map(r=>{
 const x=experiments[r.experiment],a=assoc.filter(v=>v.identifier===r.identifier);
 return '<div class="regionRow"><button data-region="'+esc(r.identifier)+'">'+esc(x.tissue)+'<br>'+esc(r.identifier)+'</button><div class="regionTrack"><button data-region="'+esc(r.identifier)+'" style="left:'+100*(r.start-lo)/span+'%;width:'+100*(r.end-r.start)/span+'%" title="'+esc(r.identifier+' '+a.map(v=>labels[v.method]).join(', '))+'" aria-label="'+esc(r.identifier)+'"></button></div><span>'+number(Math.round(r.length_bp/1000))+' kb</span></div>'
 }).join('')}).join('');
 if(!ids.includes(regionID))regionID=ids[0];regionDetails(regionID);
}
function transRows(g){return [...g.transE.map(r=>['eQTL',r]),...g.transS.map(r=>['sQTL',r])]}
function renderTrans(){
 const g=current;if(!g)return;
 const rs=transRows(g);$('transDetail').innerHTML=rs.length?table(['Type','Tissue','Variant (GRCh38)','Target gene','Nominal p','Study FDR / BH','Phenotype'],rs.map(([k,r])=>[esc(k),esc(title(r.tissue_id)),esc(r.variant_id),esc(r.gene_id??r.trans_gene_id),fmt(r.pval_nominal),fmt(r.fdr??r.pval_beta_k_bh),esc(r.trans_phenotype_id??'expression')])):'<p>'+esc(g.symbol)+' · no matching record in the two published v8 significant trans lists. This is not evidence of absence.</p>';
}
function renderTransCohort(){const found=cohortRows.filter(g=>transRows(g).length);$('transCohort').innerHTML=found.length?found.map(g=>'<button class="chip geneLink" data-gene="'+esc(g.symbol)+'">'+esc(g.symbol)+' · '+transRows(g).length+' rows</button>').join(''):'<p>No matched trans records in this cohort.</p>';}
function init(){
 rows=Object.values(data.genes);experiments=Object.fromEntries(data.superEnhancer.experiments.map(x=>[x.id,x]));
 $('tissue').innerHTML=data.tissues.map(t=>option(t,title(t))).join('');
 $('seTissue').innerHTML=option('any','All selected tissues')+Object.keys(data.superEnhancer.eligibleByTissue).sort().map(t=>option(t,t)).join('');
 const requested=new URLSearchParams(location.search).get('gene');current=data.genes[requested]??null;
 if(current&&!cohorts(current,'base'))$('cohort').value='all';
 ['cohort','filter'].forEach(id=>$(id).addEventListener('change',renderCohort));$('search').addEventListener('input',renderCohort);
 $('gene').addEventListener('change',()=>selectGene(data.genes[$('gene').value]));
 $('tissue').addEventListener('change',()=>{selectedTissue=$('tissue').value;detailQ();renderMatrix()});
 $('seTissue').addEventListener('change',renderSE);$('method').addEventListener('change',renderSE);
 $('prev').addEventListener('click',()=>{page--;renderMatrix()});$('next').addEventListener('click',()=>{page++;renderMatrix()});
 document.addEventListener('click',ev=>{const b=ev.target.closest('button');if(!b)return;if(b.dataset.tissue)selectedTissue=b.dataset.tissue;if(b.dataset.gene)selectGene(data.genes[b.dataset.gene]);else if(b.dataset.tissue){detailQ();renderMatrix()}if(b.dataset.seTissue){$('seTissue').value=b.dataset.seTissue=== $('seTissue').value?'any':b.dataset.seTissue;renderSE()}if(b.dataset.region)regionDetails(b.dataset.region)});
 $('download').addEventListener('click',()=>{const g=current;if(!g)return;const included=new Set(g.se.map(x=>x.identifier));const file={gene:g,gtex:data.gtex,trans:data.trans,superEnhancer:{...data.superEnhancer,regions:Object.fromEntries(Object.entries(data.superEnhancer.regions).filter(([k])=>included.has(k)))}};const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([JSON.stringify(file,null,2)],{type:'application/json'}));a.download=g.symbol+'-public-regulatory-evidence.json';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000)});
 renderCohort();
 $('status').textContent='Verified '+number(rows.length)+' distinct source symbols · '+number(data.superEnhancer.experiments.length)+' brain experiments · '+number(Object.keys(data.gtex.tables).length)+' cis lists. Public data retrieved '+data.sourceDate+'.';
 window.__regulationAtlas={data,cohorts,selectGene:s=>selectGene(data.genes[s]),get current(){return current?.symbol}};
}
fetch('regulation-data.json').then(r=>{if(!r.ok)throw Error('HTTP '+r.status);return r.json()}).then(d=>{data=d;init()}).catch(e=>{$('status').textContent='Unable to load regulatory data: '+e.message;console.error(e)});
