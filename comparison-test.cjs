const assert=require('node:assert/strict'),C=require('./comparison-core.js'),D=require('./comparison-data.json'),A=Object.entries(D.genes);
assert.equal(A.length,1048);assert.equal(D.meta.conflicts,31);
for(let [g,z] of A){assert.equal(z.held.every(k=>z.ids[k]!==z.anchor),true,g);if(z.held.includes('regulation'))assert.equal(z.metrics.brainE,undefined);if(z.held.includes('development'))assert.equal(z.details.development,undefined);if(z.coverage.turnover){assert(Math.abs(z.metrics.turnoverRate-Math.log(2)/z.metrics.halfLife)<1e-12);assert(z.metrics.turnoverPct>=0&&z.metrics.turnoverPct<=100)}
 if(z.metrics.srsf1Sig!==null&&z.metrics.srsf1Sig!==undefined)assert(z.metrics.srsf1Sig<=z.metrics.srsf1Tested);for(let [k,n] of Object.entries(z.details.loc||{}))assert(n>=0&&n<=z.details.locTerms);
}
for(let k of Object.keys(C.coverageNames))assert.equal(A.filter(([g,z])=>z.coverage[k]).length,D.meta.counts[k]);
assert.equal(C.filter(A,{require:'slowRich'}).length,10);assert.equal(C.filter(A,{require:'all'}).length,431);
assert.equal(C.filter(A,{query:'GRIN2B'}).find(x=>x[0]==='GRIN2B')[1].metrics.corticalHalfLife,1.472257967);
assert.equal(D.genes.GRIN2B.coverage.regulation,false);assert(D.genes.GRIN2B.held.includes('regulation'));
assert.equal(C.filter(A,{require:'srsf1hit'}).every(([g,z])=>z.metrics.srsf1Sig>0),true);
assert(C.eligible(A,'corticalHalfLife','motorHalfLife',true,true).every(([g,z])=>z.metrics.corticalHalfLife>0&&z.metrics.motorHalfLife>0));
const ts=C.rank(A,'halfLife','desc');assert(ts[0][1].metrics.halfLife>=ts[1][1].metrics.halfLife);assert(!C.finite(ts.at(-1)[1].metrics.halfLife));
assert.equal(C.percentile([4,1,3,2],.5),2.5);assert(C.csv([['GRIN2B',D.genes.GRIN2B]]).includes('"GRIN2B"'));
console.log('1048 source records, reference turnover math, ID holdouts, coverage, filters, ranks and CSV verified.');

assert.equal(D.meta.counts.evolution,938);assert(D.genes.GRIN2B.details.reactome.length>0);assert(D.genes.ATXN2L.metrics.k562MatchedPct!==null&&Number.isFinite(D.genes.ATXN2L.metrics.k562MatchedPct));
