const assert=require('node:assert/strict'),d=require('./regulation-data.json');
const rows=Object.values(d.genes),base=rows.filter(g=>['study','context'].includes(g.cohort));
assert.equal(base.length,182);assert.equal(rows.length,1048);assert.equal(d.tissues.length,14);assert.equal(Object.keys(d.gtex.tables).length,28);assert.equal(d.gtex.failures.length,0);
const counts=g=>[g.length,g.filter(x=>Object.keys(x.cisE).length).length,g.filter(x=>Object.keys(x.cisS).length).length,g.filter(x=>x.transE.length).length,g.filter(x=>x.transS.length).length,g.filter(x=>x.se.length).length];
assert.deepEqual(counts(base),[182,172,76,0,0,70]);assert.deepEqual(counts(rows),[1048,937,455,5,1,322]);
const ex=d.superEnhancer.experiments,exp=new Map(ex.map(x=>[x.id,x]));assert.equal(ex.length,13);assert.equal(new Set(ex.map(x=>x.tissue)).size,7);
for(const x of ex){assert.equal(x.assembly,'GRCh38');assert.equal(x.lifeStage,'adult');assert.ok(ex.filter(y=>x.tissue===y.tissue).length<=2)}
let associations=0;
for(const g of rows){for(const k of ['cisE','cisS'])for(const [t,rs] of Object.entries(g[k])){assert.ok(d.tissues.includes(t));for(const r of rs){assert.equal(r.gencodeId.split('.')[0],g.ensembl);assert.ok(r.qValue>=0&&r.qValue<=.05)}}for(const r of g.transE){assert.equal(r.gene_id.split('.')[0],g.ensembl);assert.ok(+r.fdr<=.05)}for(const r of g.transS){assert.equal(r.trans_gene_id.split('.')[0],g.ensembl);assert.ok(+r.pval_beta_k_bh<=.05)}
assert.equal(g.se.length,new Set(g.se.map(a=>a.associationId)).size);
for(const a of g.se){associations++;assert.equal(a.ensemblId,g.ensembl);assert.ok(['transcript_overlap','nearest_tss','tss_within_50kb'].includes(a.method));const r=d.superEnhancer.regions[a.identifier];assert.ok(r&&exp.has(r.experiment));assert.ok(r.end>r.start&&r.end-r.start===r.length_bp&&r.is_super)}}
assert.equal(Object.keys(d.superEnhancer.regions).length,1842);
console.log('Regulation evidence checks passed',counts(rows),associations,'association rows incl. gene aliases');
