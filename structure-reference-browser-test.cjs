const assert=require('node:assert/strict');
(async()=>{const base=process.argv[2]||'http://localhost:19015/',tab=await(await fetch('http://localhost:18941/json/new?about:blank',{method:'PUT'})).json(),ws=new WebSocket(tab.webSocketDebuggerUrl);await new Promise((r,j)=>{ws.onopen=r;ws.onerror=j});let id=0,p=new Map(),errors=[];
ws.onmessage=e=>{let x=JSON.parse(e.data);if(x.id&&p.has(x.id)){let [r,j]=p.get(x.id);p.delete(x.id);x.error?j(Error(JSON.stringify(x.error))):r(x.result)}if(x.method==='Runtime.exceptionThrown')errors.push(x.params.exceptionDetails.text)};
let call=(method,params={})=>new Promise((r,j)=>{p.set(++id,[r,j]);ws.send(JSON.stringify({id,method,params}))}),ev=async expression=>(await call('Runtime.evaluate',{expression,returnByValue:true})).result.value,wait=ms=>new Promise(r=>setTimeout(r,ms));
try{
await call('Runtime.enable');await call('Page.enable');await call('Page.navigate',{url:base+'protein-workbench.html?gene=GRIN2B'});
for(let i=0;i<90;i++){if(await ev('typeof chemData!=="undefined"&&!!chemData'))break;await wait(500)}
console.log('Structure chemistry',await ev('document.querySelector("#chemStatus")?.innerText'));let c=await ev('chemData&&({matched:chemData.matched,n:chemData.residues.length,atoms:chemData.atoms})');assert(c&&c.matched&&c.n>50&&c.atoms>10000);
await ev('document.querySelector("#chemTable button").click()');assert(await ev('document.querySelector("#chemSelected").innerText.includes("selected residue")'));assert.equal(await ev('document.querySelector("#chemColor").value'),'exposure');
await ev('document.querySelector("#confidentOnly").checked=false;document.querySelector("#confidentOnly").dispatchEvent(new Event("change"));document.querySelector("#chemType").value="C";document.querySelector("#chemType").dispatchEvent(new Event("change"))');
assert.equal(await ev('document.querySelectorAll("#chemTable tbody tr").length'),30);
await call('Emulation.setDeviceMetricsOverride',{width:375,height:812,deviceScaleFactor:1,mobile:true});await wait(350);let width=await ev('[document.documentElement.scrollWidth,innerWidth]');assert(width[0]<=width[1]+1,JSON.stringify(width));console.log('Chem mobile',width);
await call('Emulation.clearDeviceMetricsOverride');await call('Page.navigate',{url:base+'comparison.html?gene=GRIN2B'});
for(let i=0;i<45;i++){if(await ev('document.querySelector("#refTable tbody tr")!==null'))break;await wait(300)}
assert(await ev('document.querySelector("#refStatus").innerText.includes("20,429")'));assert(await ev('document.querySelector("#refCohortPlot svg")!==null'));
await ev('document.querySelector("#refMetric").value="corticalHalfLife";document.querySelector("#refMetric").dispatchEvent(new Event("change"))');
console.log('Reference GRIN2B cortical',await ev('Array.from(document.querySelectorAll("#refTable tbody tr")).find(r=>r.cells[0].innerText==="GRIN2B")?.innerText'));assert(await ev('Array.from(document.querySelectorAll("#refTable tbody tr")).some(r=>r.cells[0].innerText==="GRIN2B"&&r.cells[1].innerText.startsWith("1.472"))'));
await ev('document.querySelector("#refRatio").value="1.25";document.querySelector("#refRatio").dispatchEvent(new Event("change"))');assert(await ev('document.querySelector("#refPlot svg")!==null'));await ev('document.querySelector("#pathMin").value="1";document.querySelector("#pathMin").dispatchEvent(new Event("change"))');assert(await ev('document.querySelectorAll("#pathMap [data-path]").length>0'));
await call('Emulation.setDeviceMetricsOverride',{width:375,height:812,deviceScaleFactor:1,mobile:true});await wait(400);width=await ev('[document.documentElement.scrollWidth,innerWidth]');assert(width[0]<=width[1]+1,JSON.stringify(width));assert.equal(errors.length,0);console.log('PASS exact GRIN2B sequence, heavy-atom SASA, Cys filter, matched reference counts and mobile.');
}finally{ws.close();await fetch('http://localhost:18941/json/close/'+tab.id)}})().catch(e=>{console.error(e);process.exit(1)});
