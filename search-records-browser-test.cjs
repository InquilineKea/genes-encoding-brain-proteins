const assert=require('node:assert/strict');
(async()=>{const base=process.argv[2]||'http://localhost:19015/',tab=await(await fetch('http://localhost:18941/json/new?about:blank',{method:'PUT'})).json(),ws=new WebSocket(tab.webSocketDebuggerUrl);await new Promise((r,j)=>{ws.onopen=r;ws.onerror=j});let id=0,p=new Map(),errors=[];
ws.onmessage=e=>{let x=JSON.parse(e.data);if(x.id&&p.has(x.id)){let [r,j]=p.get(x.id);p.delete(x.id);x.error?j(Error(JSON.stringify(x.error))):r(x.result)}if(x.method==='Runtime.exceptionThrown')errors.push(x.params.exceptionDetails.text)};
let call=(method,params={})=>new Promise((r,j)=>{p.set(++id,[r,j]);ws.send(JSON.stringify({id,method,params}))}),ev=async expression=>(await call('Runtime.evaluate',{expression,returnByValue:true})).result.value,wait=ms=>new Promise(r=>setTimeout(r,ms));
try{
await call('Runtime.enable');await call('Page.enable');await call('Page.navigate',{url:base+'gene-records.html'});for(let i=0;i<45;i++){if(await ev('document.querySelectorAll("[data-directory-row]").length===1048'))break;await wait(250)}
assert.equal(await ev('document.querySelectorAll("[data-directory-row]").length'),1048);
await ev('document.querySelector("[data-directory-search]").value="KDM5B";document.querySelector("[data-directory-search]").dispatchEvent(new Event("input"))');assert.equal(await ev('document.querySelectorAll("[data-directory-row]:not([hidden])").length'),1);
await call('Page.navigate',{url:base+'genes/kdm5b.html'});for(let i=0;i<30;i++){if(await ev('document.querySelector("h1")?.innerText==="KDM5B"'))break;await wait(200)}
assert(await ev('document.body.innerText.includes("Barnes maze")'));assert.equal(await ev('document.querySelectorAll("link[rel=canonical]").length'),1);
await call('Emulation.setDeviceMetricsOverride',{width:375,height:812,deviceScaleFactor:1,mobile:true});await wait(400);let w=await ev('[document.documentElement.scrollWidth,innerWidth]');assert(w[0]<=w[1]+1,JSON.stringify(w));console.log('gene mobile',w);
await call('Page.navigate',{url:base+'records/cpx-285.html'});for(let i=0;i<30;i++){if(await ev('document.querySelector("h1")?.innerText.includes("GluN2B")'))break;await wait(200)}
assert(await ev('document.body.innerText.includes("Q13224")&&document.body.innerText.includes("physical interaction")'));w=await ev('[document.documentElement.scrollWidth,innerWidth]');assert(w[0]<=w[1]+1);console.log('complex mobile',w);
assert.equal(errors.length,0);console.log('PASS static gene/complex evidence, exact index links, client filter, canonical, mobile layout.');
}finally{ws.close();await fetch('http://localhost:18941/json/close/'+tab.id)}})().catch(e=>{console.error(e);process.exit(1)});
