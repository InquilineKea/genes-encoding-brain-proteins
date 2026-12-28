const assert=require('node:assert/strict'),fs=require('node:fs'),crypto=require('node:crypto'),N=require('./network-core.js'),D=require('./network-data.json');
const C=require('./comparison-data.json'),M=require('./mechanism-data.json'),X=require('./complex-data.json');
for(const [f,h] of Object.entries(D.meta.sources))assert.equal(crypto.createHash('sha256').update(fs.readFileSync(f)).digest('hex'),h);
assert.equal(Object.keys(D.nodes).length,1048);
let byAcc={};for(let [g,z] of Object.entries(D.nodes))if(z.graphEligible){assert(z.accession);assert(!byAcc[z.accession]);byAcc[z.accession]=g;assert.equal(C.genes[g].accession,M.genes[g].accession);assert(!C.genes[g].proteinMismatch)}
assert.equal(Object.keys(byAcc).length,D.meta.eligible);
let raw=new Map(X.complexes.map(e=>[e.id,e])),count={physical:0,otherComplex:0,reactome:0};for(let [id,e] of Object.entries(D.events)){
 count[e.kind]++;
 for(let [g,records] of Object.entries(e.members)){let z=D.nodes[g];assert(z.graphEligible);
 if(e.kind==='reactome'){let p=C.genes[g].details.reactome.find(p=>p.id===id);assert(p);assert.deepEqual(records,[...new Set(p.codes)].sort());assert.equal(e.name,p.name)}
 else{let p=raw.get(id);assert(p);assert.equal(e.kind,p.physical?'physical':'otherComplex');assert.deepEqual(records,p.proteins.filter(r=>r.id===z.accession).map(r=>r.n))}
 }
}
assert.deepEqual(count,D.meta.events);assert.equal(new Set(Object.values(D.events).flatMap(e=>Object.keys(e.members))).size,D.meta.linked);
let g=N.build(D),x=N.neighbors(g,'GRIN2B').find(n=>n.gene==='GRIN1');assert.equal(x.physical,1);assert(x.events.includes('CPX-285'));assert.deepEqual(N.path(g,'GRIN2B','GRIN1').map(x=>x.id),['GRIN2B','CPX-285','GRIN1']);assert.equal(N.path(N.build(D,{reactome:false,physical:false}),'GRIN2B','GRIN1'),null);
let p=N.build(D,{reactome:false});assert(N.neighbors(p,'GRIN2B').every(n=>n.physical>0&&n.reactome===0));let a=N.build(D,{maxSize:10});assert(Object.values(a.events).every(e=>e.kind!=='reactome'||e.mappedCount<=10));
for(let e of Object.values(g.events).filter(e=>e.kind==='reactome'))for(let gene of e.retained)assert(e.members[gene].includes('TAS'));
let scope=N.build(D,{scope:'priority'});assert(Object.keys(scope.index).every(k=>/^[ABC]/.test(D.nodes[k].tier)));
let multi=N.path(g,'GRIN2B','KDM5B',4);if(multi){assert(multi.length<=9);for(let i=1;i<multi.length;i+=2)assert(g.events[multi[i].id].retained.includes(multi[i-1].id)&&g.events[multi[i].id].retained.includes(multi[i+1].id))}
console.log('PASS: exact source event membership, identity/source hashes, known receptor route, physical/Reactome separation, TAS and size gates, scope, bounded shortest routes');
