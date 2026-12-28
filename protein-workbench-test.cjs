const assert=require('node:assert/strict');
(async()=>{
 const tab=await (await fetch('http://localhost:18941/json/new?about:blank',{method:'PUT'})).json();
 const ws=new WebSocket(tab.webSocketDebuggerUrl);await new Promise((r,j)=>{ws.onopen=r;ws.onerror=j});
 let id=0,pending=new Map(),errors=[];
 ws.onmessage=e=>{const x=JSON.parse(e.data);if(x.id&&pending.has(x.id)){let [r,j]=pending.get(x.id);pending.delete(x.id);x.error?j(Error(JSON.stringify(x.error))):r(x.result)}if(x.method==='Runtime.exceptionThrown')errors.push(x.params.exceptionDetails.text)};
 const call=(method,params={})=>new Promise((r,j)=>{pending.set(++id,[r,j]);ws.send(JSON.stringify({id,method,params}))});
 const evalJS=async s=>(await call('Runtime.evaluate',{expression:s,returnByValue:true})).result.value;
 const wait=ms=>new Promise(r=>setTimeout(r,ms));
 try{
 await call('Runtime.enable');await call('Page.enable');await call('Page.navigate',{url:'http://localhost:19015/protein-workbench.html?gene=GRIN2B'});
 for(let i=0;i<30;i++){await wait(500);if(await evalJS("document.querySelector('#selected')?.innerText.includes('GRIN2B')"))break}
 console.log(await evalJS("document.querySelector('#selected').innerText"));
 assert(await evalJS("document.querySelector('#turnover').innerText.includes('Source average half-life')"));
 assert(await evalJS("document.querySelector('#oxidation').innerText.includes('Human reference percentile')"));
 assert(await evalJS("document.querySelector('#localization').innerText.includes('not probabilities')"));
 for(let i=0;i<35;i++){await wait(500);if(!(await evalJS("document.querySelector('#structure-status').innerText.includes('Retrieving')")))break}
 console.log('Structure:',await evalJS("document.querySelector('#structure-status').innerText"));
 const num=await evalJS('points.length');console.log('C-alpha count',num);
 assert(num>3);
 await evalJS("choose('ATXN2L')");
 assert(await evalJS("document.querySelector('#srsf1').innerText.includes('5 /')"));
 assert(await evalJS("document.querySelector('#srsf1').innerText.includes('3 /')"));
 console.log('Perturbation:', await evalJS("document.querySelector('#srsf1').innerText.slice(0,400)"));
 await call('Emulation.setDeviceMetricsOverride',{width:375,height:812,deviceScaleFactor:1,mobile:true});
 await wait(300);assert(await evalJS("document.documentElement.scrollWidth <= window.innerWidth+1"));
 assert.equal(errors.length,0,errors.join(';')); console.log('PASS: real data, structure, two-cell perturbation and mobile layout');
 }finally{ws.close();await fetch('http://localhost:18941/json/close/'+tab.id)}
})().catch(e=>{console.error(e);process.exitCode=1});
