const C=require('./evolution-core.js'),d=require('./evolution-data.json'),assert=require('node:assert/strict');
assert.equal(d.ensemblRelease,116);assert.equal(d.nuclearCodingGenes,20094);
assert.equal(d.records.filter(x=>x.class==='study').length,139);assert.equal(d.records.filter(x=>x.class==='context').length,42);
assert.ok(d.records.filter(x=>x.class==='eastAsian').length>=60);assert.equal(d.holds['ATP2A1-AS1'].currentSymbol,'ATP2A1-AS1');
assert.equal(d.baselineIds.length,d.baselineSampleN);assert.equal(new Set(d.baselineIds).size,d.baselineSampleN);
for(let [s,b]of Object.entries(d.background)){assert.ok(b.n>14000);assert.equal(b.humanIdentity.length,b.n);assert.equal(b.omega.length,b.sampleOmegaN);assert.ok(b.sampleOneToOne<=b.sampleN);assert.ok(b.sampleOmegaN<=b.sampleOneToOne);assert.ok(b.omega.every(Number.isFinite));assert.ok(b.humanIdentity.every(x=>x>=0&&x<=100));}
for(let r of d.records)for(let [sp,hs]of Object.entries(r.homology))for(let h of hs){let e=h.estimate;if(e?.omega!==null&&Number.isFinite(e?.omega)){assert.equal(h.confidence,1);assert.equal(h.type,'ortholog_one2one');assert.equal(hs.length,1);assert.ok(e.alignedCodons>=100);assert.ok(e.synChanges>=3);assert.ok(e.dS>=.002&&e.dS<=1);assert.ok(e.humanCoverage>=.8&&e.targetCoverage>=.8);assert.ok(!e.hold)}
if(e?.hold)assert.equal(C.metric(r,sp,'omega'),null);
for(let w of e?.windows||[]){if(w.omega!==null){assert.ok(w.alignedCodons>=60&&w.synChanges>=3&&w.dS>=.002&&w.dS<=1);assert.ok(!w.hold)}assert.ok(w.end-w.start+1<=100)}}
const r=d.records.find(x=>x.symbol==='GRIN2B');assert.equal(C.metric(r,'mouse','humanIdentity'),98.5175);assert.ok(C.metric(r,'mouse','omega')<.02);
assert.equal(C.metric(d.records.find(x=>x.symbol==='ANK3'),'mouse','omega'),null);
assert.equal(C.percentile([0,1,1,2],1),50);assert.equal(C.quantile([0,1,2,3],.5),1.5);assert.equal(C.histogram([0,1,2],2,0,2).bins.reduce((a,b)=>a+b,0),3);assert.equal(C.heatMetric({omega:null},'omega'),null);assert.equal(C.heatMetric({alignedCodons:100,nonSynChanges:2},'nonSynChanges'),2);
assert.equal(C.metric({homology:{x:[{type:'ortholog_one2one',confidence:1,estimate:{omega:null,dN:.01}}]}},'x','dN'),null);
console.log('Genome-wide background, study/EAS roster, reference sample, estimates, window gates, percentiles and identity checks passed.');
assert.ok(d.records.filter(x=>x.class==='global2018').length>600);
assert.ok(d.records.filter(x=>x.class==='eastExtended').length>100);
assert.ok(d.baselineIds.every(id=>!d.records.some(r=>r.class!=='reference'&&r.id===id)));
assert.ok(d.expansion.alignedRequestBudget>=64);
for(const r of d.records)for(const [sp,hs] of Object.entries(r.homology)){if(hs.some(h=>h.identitySource?.includes('BioMart'))&&!hs.some(h=>h.estimate))assert.equal(C.metric(r,sp,'omega'),null);}
