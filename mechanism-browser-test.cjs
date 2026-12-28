const assert=require('node:assert/strict');
(async()=>{const base=process.argv[2]||'http://localhost:19015/',tab=await(await fetch('http://localhost:18941/json/new?about:blank',{method:'PUT'})).json(),ws=new WebSocket(tab.webSocketDebuggerUrl);await new Promise((r,j)=>{ws.onopen=r;ws.onerror=j});let id=0,p=new Map(),errors=[];
ws.onmessage=e=>{let x=JSON.parse(e.data);if(x.id&&p.has(x.id)){let [r,j]=p.get(x.id);p.delete(x.id);x.error?j(Error(JSON.stringify(x.error))):r(x.result)}if(x.method==='Runtime.exceptionThrown')errors.push(x.params.exceptionDetails.text)};
let call=(method,params={})=>new Promise((r,j)=>{p.set(++id,[r,j]);ws.send(JSON.stringify({id,method,params}))}),ev=async expression=>(await call('Runtime.evaluate',{expression,returnByValue:true})).result.value,wait=ms=>new Promise(r=>setTimeout(r,ms));
try{
await call('Runtime.enable');await call('Page.enable');await call('Page.navigate',{url:base+'mechanism.html?gene=KDM5B'});
for(let i=0;i<50;i++){if(await ev('document.querySelectorAll(".flagship").length===5'))break;await wait(250)}
assert.equal(await ev('document.querySelectorAll(".flagship").length'),5);assert.equal(await ev('document.querySelectorAll("#rareAnchors tbody tr").length'),7);
assert(await ev('document.querySelector("#humanEvidence").innerText.includes("9.60e-11")'));assert(await ev('document.querySelector("#primaryEvidence").innerText.includes("Barnes maze")'));
await ev('document.querySelector("#searchGene").value="ANKRD12";document.querySelector("#selectGene").click()');assert(await ev('document.querySelector("#tierTag").innerText.includes("C1")')); // corrected below
await ev('document.querySelector("#searchGene").value="PTPRD";document.querySelector("#selectGene").click()');assert(await ev('document.querySelector("#primaryEvidence").innerText.includes("learning and memory impairments were not observed")'));
await ev('document.querySelector("#searchGene").value="GRM3";document.querySelector("#selectGene").click()');assert(await ev('document.querySelector("#patchEvidence").innerText.includes("0.438")'));assert(await ev('document.querySelector("#tierTag").innerText.includes("A2")'));
await ev('Array.from(document.querySelectorAll("[data-lens]")).find(x=>x.dataset.lens==="0,0").click()');assert(await ev('document.querySelector("#rows").innerText.startsWith("3 source records")'));await ev('document.querySelector("#clearLens").click()');
await call('Emulation.setDeviceMetricsOverride',{width:375,height:812,deviceScaleFactor:1,mobile:true});await wait(500);let w=await ev('[document.documentElement.scrollWidth,innerWidth]');console.log(w);assert(w[0]<=w[1]+1);assert.equal(errors.length,0);console.log('PASS: five flagship genes, seven rare anchors, primary evidence, negative results, exact cell correlations, frontier filter and mobile.');
}finally{ws.close();await fetch('http://localhost:18941/json/close/'+tab.id)}})().catch(e=>{console.error(e);process.exit(1)});
