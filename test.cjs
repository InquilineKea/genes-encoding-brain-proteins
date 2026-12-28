const assert=require('node:assert/strict'),{readFileSync}=require('node:fs'),{runInNewContext}=require('node:vm');
let d=JSON.parse(readFileSync('data.json')),g=d.genes,by=new Map(g.map(x=>[x.symbol,x]));
assert.equal(g.length,140);assert.equal(by.size,140);assert.equal(g.filter(x=>x.common2017).length,52);assert.equal(g.filter(x=>x.common2017==='MAGMA gene-based').length,47);
let rare=g.filter(x=>x.rare2026);assert.equal(rare.length,26);assert.equal(rare.filter(x=>x.rare2026.observedSignificant).length,5);assert.equal(rare.filter(x=>x.rare2026.prior.startsWith('DDG2P')).length,14);
assert.ok(rare.every(x=>x.rare2026.p<5.03e-6&&x.rare2026.observedCarriers<=x.rare2026.carriers&&(x.rare2026.test==='SKAT-O'?x.rare2026.betaSD===null:x.rare2026.betaSD<0)));
let m=g.filter(x=>x.morph2023);assert.equal(m.length,62);assert.equal(m.filter(x=>x.morph2023.tdl).length,42);assert.equal(m.filter(x=>x.morph2023.ap).length,33);assert.equal(m.filter(x=>x.morph2023.ap&&x.morph2023.tdl).length,13);
assert.ok(m.every(x=>Object.values(x.morph2023).every(s=>Math.abs(s.r*s.r-s.r2)<1e-12&&s.p>0&&Math.sign(s.t)===Math.sign(s.r))));
assert.equal(g.filter(x=>x.protein).length,139);assert.equal(g.filter(x=>x.protein?.annotations.length).length,135);assert.ok(!by.get('ATP2A1-AS1').protein&&by.get('ATP2A1-AS1').noncoding);
assert.ok(g.every(x=>(x.protein?.annotations||[]).every(a=>a.groups.length&&a.term&&a.source&&['experimental','inferred'].includes(a.type))));
assert.ok(g.every(x=>(x.protein?.annotations||[]).filter(a=>a.groups.includes('spine')).every(a=>/dendritic spine|spine head|spine neck/i.test(a.term))));
assert.ok(by.get('ANK3').protein.annotations.some(a=>a.groups.includes('ais')&&a.type==='experimental'));
assert.deepEqual(Object.values(d.phenotypes.tdl).map(a=>a.length),[25,38,20,11,6,10]);assert.deepEqual(Object.values(d.phenotypes.ap).map(a=>a.length),[53,85,53,27,14,26]);
let js=readFileSync('app.js','utf8'),s=js.slice(js.indexOf('function treeModel'),js.indexOf('function drawTree')),c={};runInNewContext(s+';this.tree=treeModel;this.cross=shollCross',c);
const seg=c.tree(3,90);assert.equal(seg.length,5*(2**4-1));assert.ok(seg.every(q=>Math.abs(Math.hypot(q.nx-q.x,q.ny-q.y)-q.L)<1e-9));assert.equal(c.cross(seg,1),5);assert.equal(c.cross(seg,100000),0);
assert.equal(c.cross([{x:-2,y:0,nx:2,ny:0}],1),2);
console.log('All 140 source records, rare test semantics, 62 expression records, annotation gates, phenotype sample counts and Sholl geometry verified.');
const cable=require('./cable.js');
for(let depth of [1,3,5])for(let power of [1,1.5,2.5]){let t=cable.makeTree(depth,90,1.5,power),q=cable.solve(t,150,20000,t.tips[0]);assert.ok(Math.abs(q.closure-1)<1e-9&&q.maxResidual<1e-8);assert.ok(q.transfer>0&&q.transfer<1&&q.Rin>0&&q.voltage.every(v=>v>=0&&v<=q.input+1e-10))}
let rt=cable.makeTree(3,90,1.5,1.5);for(let i=1;i<rt.nodes.length;i++){let kids=rt.nodes.filter(n=>n.parent===i);if(kids.length===2)assert.ok(Math.abs(kids.reduce((s,n)=>s+n.r**1.5,0)-rt.nodes[i].r**1.5)<1e-12)}
console.log('Passive tree: Rall branching, nonnegative voltages and Kirchhoff/current closure verified across nine parameter cases.');
