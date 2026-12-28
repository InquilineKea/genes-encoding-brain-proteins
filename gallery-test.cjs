const assert=require('node:assert/strict');
(async()=>{
const tab=await(await fetch('http://localhost:18941/json/new?about:blank',{method:'PUT'})).json();
const ws=new WebSocket(tab.webSocketDebuggerUrl);await new Promise((r,j)=>{ws.onopen=r;ws.onerror=j});
let id=0,p=new Map(),errors=[];ws.onmessage=e=>{let x=JSON.parse(e.data);if(x.id&&p.has(x.id)){let [r,j]=p.get(x.id);p.delete(x.id);x.error?j(Error(JSON.stringify(x.error))):r(x.result)}if(x.method==='Runtime.exceptionThrown')errors.push(x.params.exceptionDetails.text)};
let call=(method,params={})=>new Promise((r,j)=>{p.set(++id,[r,j]);ws.send(JSON.stringify({id,method,params}))}),ev=async expression=>(await call('Runtime.evaluate',{expression,returnByValue:true})).result.value;
async function waitFor(expr,seconds=45){for(let i=0;i<seconds*4;i++){if(await ev(expr))return;await new Promise(r=>setTimeout(r,250))}throw Error('wait failed '+expr+' '+JSON.stringify(await ev('document.body.innerText.slice(0,2500)')))}
try{
 await call('Runtime.enable');await call('Page.enable');await call('Page.navigate',{url:'http://localhost:19015/gallery.html?gene=KDM5B&compare=GRM3'});
 await waitFor('window.__gallery?.states?.every(s=>s.model)');
 let d=await ev('window.__gallery.states.map(s=>({g:s.gene,mode:s.mode,n:s.model.ca.length,atoms:s.model.atomCount,exact:s.model.exact,features:s.features.length,url:s.model.meta.pdbUrl}))');console.log('default',d);
 assert(d[0].g==='KDM5B'&&d[1].g==='GRM3');assert(d.every(x=>x.n>800&&x.atoms>x.n&&x.exact&&x.features>0&&x.url.startsWith('https://alphafold.ebi.ac.uk/')));
 await ev('document.querySelector("#features0 button").click()');assert(await ev('__gallery.states[0].selection.start')>0);assert((await ev('document.getElementById("res0").textContent')).includes('modeled residues'));console.log('feature',await ev('document.getElementById("res0").textContent'));
 await ev('document.getElementById("rend0").value="cpu";document.getElementById("rend0").dispatchEvent(new Event("change"))');assert.equal(await ev('__gallery.states[0].mode'),'cpu');assert(await ev('__gallery.states[0].projected.length')>1000);
 await ev('document.getElementById("rep1").value="stick";document.getElementById("rep1").dispatchEvent(new Event("change"))');await ev('window.__gallery.selectResidue(window.__gallery.states[1],100)');assert.equal(await ev('__gallery.states[1].selection.start'),100);
 await call('Emulation.setDeviceMetricsOverride',{width:390,height:844,deviceScaleFactor:1,mobile:true});await new Promise(r=>setTimeout(r,350));let width=await ev('[document.documentElement.scrollWidth,innerWidth]');console.log('mobile',width);assert(width[0]<=width[1]+1);assert.deepEqual(errors,[]);
 console.log('PASS exact AlphaFold coordinates, feature selection and residue, CPU fallback, mobile layout');
}finally{ws.close();await fetch('http://localhost:18941/json/close/'+tab.id)}})().catch(e=>{console.error(e);process.exit(1)});
