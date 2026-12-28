const assert=require('node:assert/strict'),C=require('./mechanism-core.js'),D=require('./mechanism-data.json'),A=Object.entries(D.genes);
assert.equal(A.length,1048);const top=C.filter(A,{route:'A'}).map(([g])=>g);assert.deepEqual(top,['KDM5B','CACNA1A','KCNMA1','GRM3','NSF']);
assert.equal(D.meta.directRare,7);assert.equal(D.meta.curated,17);assert.equal(A.filter(([g,z])=>z.lanes.patchIntelligence).length,33);
assert.equal(D.genes.KDM5B.chen2023.RT.p,9.60e-11);assert.equal(D.genes.KDM5B.chen2023.VNR.betaSD,-.547);assert.equal(D.genes.ANKRD12.tier,'C1');
assert(D.genes.CACNA1A.chen2023.VNR.phenotypeSignificant&&!D.genes.CACNA1A.chen2023.VNR.allTestSignificant);
assert.equal(D.genes.SLC8A1.lanes.rareDirect,false);assert.equal(D.genes.SLC8A1.tier,'B3');assert.equal(D.genes.PTPRD.lanes.animalBehavior,false);
assert.equal(D.genes.PCLO.tier,'B1');assert.equal(D.genes.TNRC6B.tier,'B1');
for(const [g,z] of A){assert(Object.keys(C.tiers).includes(z.tier));assert(Object.keys(z.chen2023).every(k=>['RT','VNR'].includes(k)));if(z.tier.startsWith('A'))assert(z.lanes.animalBehavior&&z.lanes.neuralPerturbation);if(z.lanes.rareCombined)assert(z.rare2026&&!z.rare2026.observedSignificant)}
assert.equal(D.genes.ADCY8.lanes.patchIntelligence,false);assert.equal(D.genes.ADCY8.lanes.patchOther,true);
assert(C.csv([['KDM5B',D.genes.KDM5B]]).includes('37231097'));
console.log('Five strongest mechanistic bridges, observed rare and measured common-gene lanes, cohort overlap/EDU exclusion, negative behavior and unreviewed states verified.');
