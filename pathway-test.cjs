const assert=require('node:assert/strict'),C=require('./pathways-core.js'),P=require('./pathway-data.json'),D=require('./development-data.json'),A=require('./data.json');
assert.equal(A.genes.length,140);assert.equal(P.studySymbols.length,140);assert.equal(P.contextGenes.length,42);assert.equal(Object.keys(P.genes).length,182);assert.equal(Object.keys(D.genes).length,181);assert.equal(D.nStudyMatched,139);assert.equal(D.nContextMatched,42);assert.deepEqual(Object.keys(D.holds),['ATP2A1-AS1']);assert.equal(D.nSourceRows,52376);assert.equal(D.nSamples,524);assert.equal(D.nDonors,42);assert.equal(D.nRegions,26);
assert.equal(new Set(P.studySymbols.concat(P.contextGenes.map(x=>x.symbol))).size,182);assert.equal(P.groups.length,16);
assert.equal(D.genes.ADGRB2.sourceSymbol,'BAI2');assert.equal(D.genes.ADTRP.sourceSymbol,'C6orf105');assert.equal(D.genes.NYAP2.sourceSymbol,'KIAA1486');assert.equal(D.genes.SHANK3.method,'Exact Entrez Gene ID');
assert.equal(D.genes.DCC.regions.CORTEX[0][0],20.428);assert.equal(D.genes.SHANK3.regions.CORTEX[4][0],26.255);
for(let [g,row]of Object.entries(D.genes)){
 assert.ok(Object.keys(row.regions).length===27);
 for(let a of Object.values(row.regions)){assert.equal(a.length,10);for(let v of a){if(!v)continue;assert.equal(v.length,5);assert.ok(v[0]>=0&&v[3]>=1&&v[4]>=v[3]);if(v[3]===1)assert.equal(v[1],null);else assert.ok(v[1]<=v[0]&&v[0]<=v[2]);}}
}
for(let m of P.groups){for(let [g,v]of Object.entries(m.members)){assert.ok(P.genes[g]);assert.ok(v.go.length||v.reactome.length);for(let k of v.go)assert.ok(P.genes[g].go.some(x=>x.id===k));for(let k of v.reactome)assert.ok(P.pathways[k].members[g]);}}
for(let [k,v]of Object.entries(P.pathways))for(let [g,codes]of Object.entries(v.members)){assert.ok(Array.isArray(codes)&&codes.length>0);assert.deepEqual(P.genes[g].pathways[k],codes)}
assert.equal(Object.keys(P.pathways).length,696);assert.equal(Object.values(P.pathways).reduce((n,x)=>n+Object.keys(x.members).length,0),1973);
const glut=P.groups.find(x=>x.id==='glutamate');assert.ok(glut.members.GRM3&&glut.members.GRM8);assert.equal(C.members(P,glut,P.studySymbols).length,8);assert.equal(C.members(P,glut,Object.keys(P.genes)).length,31);assert.ok(C.members(P,glut,Object.keys(P.genes),'experimental').length<=31);
assert.deepEqual(C.jaccard(['A','B'],['B','C']),{n:1,total:3,ratio:1/3,genes:['B']});assert.equal(C.jaccard([],[]).ratio,null);assert.equal(C.peak([[1,null,null,1,1],[3,2,4,2,2]],2).index,1);assert.equal(C.peak([[1,null,null,1,1]],2),null);assert.equal(C.earlyAdult([[1,0,2,2,2],null],2),null);assert.ok(C.series(D,'ATP2A1-AS1','CORTEX').every(x=>x===null));assert.equal(C.csv([['a,b','a"b']]),'"a,b","a""b"');
console.log('Study/context separation, 181 stable mappings, 524 samples/42 donors, all donor summary bounds, 1973 exact pathway pairs, GO membership evidence, peak/Jaccard/export tests passed.');
