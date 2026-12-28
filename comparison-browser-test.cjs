const assert=require('node:assert/strict');
(async()=>{const base=process.argv[2]||'http://localhost:19015/';
const tab=await(await fetch('http://localhost:18941/json/new?about:blank',{method:'PUT'})).json(),ws=new WebSocket(tab.webSocketDebuggerUrl);await new Promise((r,j)=>{ws.onopen=r;ws.onerror=j});let id=0,p=new Map(),errors=[];
ws.onmessage=e=>{let x=JSON.parse(e.data);if(x.id&&p.has(x.id)){let [r,j]=p.get(x.id);p.delete(x.id);x.error?j(Error(JSON.stringify(x.error))):r(x.result)}if(x.method==='Runtime.exceptionThrown')errors.push(x.params.exceptionDetails.text)};
let call=(method,params={})=>new Promise((r,j)=>{p.set(++id,[r,j]);ws.send(JSON.stringify({id,method,params}))}),ev=async expression=>(await call('Runtime.evaluate',{expression,returnByValue:true})).result.value;
try{await call('Runtime.enable');await call('Page.enable');await call('Page.navigate',{url:base+'comparison.html?gene=NTNG2'});for(let i=0;i<50;i++){await new Promise(r=>setTimeout(r,250));if(await ev('document.querySelectorAll(".dot").length>100'))break;}
console.log("DEBUG",await ev("document.querySelector('#coverageKpis').innerText"),await ev("document.querySelectorAll('.dot').length"),errors);assert(await ev('document.querySelectorAll(".dot").length>100'));assert(await ev('document.querySelector("#pins").innerText.includes("NTNG2")'));assert(await ev('document.querySelector("#coverageKpis").innerText.includes("1,048")'));
await ev('document.querySelector("#require").value="slowRich";document.querySelector("#require").dispatchEvent(new Event("change"))');
assert.equal(await ev('document.querySelectorAll(".dot").length'),10);
assert(await ev('document.querySelector("#matrixCount").innerText.includes("10 matching")'));
await ev('document.querySelector(".dot[data-g=NTNG2]").dispatchEvent(new MouseEvent("click"))');assert(await ev('document.querySelector("#pins").innerText.includes("NTNG2")'));
await ev('document.querySelector("#presets button:nth-child(3)").click()');assert(await ev('document.querySelector("#logx").checked&&document.querySelector("#logy").checked'));assert(await ev('document.querySelectorAll(".dot").length>100'));
await ev('document.querySelector("#pinSearch").value="SLC1A2";document.querySelector("#add").click()');assert(await ev('document.querySelector("#pins").innerText.includes("SLC1A2")'));
await ev('document.querySelector("[data-loc=mito]").dispatchEvent(new MouseEvent("click"))');assert.equal(await ev('document.querySelector("#loc").value'),'mito');
await ev('document.querySelector("#region").value="HIP";document.querySelector("#region").dispatchEvent(new Event("change"))');assert(await ev('document.querySelector("#developmentPlot")?.innerText.length>0'));
await call('Emulation.setDeviceMetricsOverride',{width:375,height:812,deviceScaleFactor:1,mobile:true});await new Promise(r=>setTimeout(r,500));let widths=await ev('[document.documentElement.scrollWidth,innerWidth]');console.log('Mobile widths',widths);assert(widths[0]<=widths[1]+1);assert.equal(errors.length,0);console.log('PASS: real source records, preset intersections, pins, compartment controls, developmental curves and mobile layout.');
}finally{ws.close();await fetch('http://localhost:18941/json/close/'+tab.id)}})().catch(e=>{console.error(e);process.exit(1)});
