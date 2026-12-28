const assert=require('node:assert/strict'),S=require('./structure-chemistry-core.js'),R=require('./reference-core.js'),D=require('./protein-reference-data.json'),F=require('./protein-sequence-features.json');
let atoms=[{name:'SG',res:'CYS',chain:'A',r:1,ins:' ',x:0,y:0,z:0,q:97,rad:3.2,aa:'C'},{name:'CA',res:'CYS',chain:'A',r:1,ins:' ',x:1.8,y:0,z:0,q:97,rad:3.1,aa:'C'}];
const lone=atoms.slice(0,1);assert(Math.abs(S.area(lone,0,S.spatial(lone),S.sphere(96))-4*Math.PI*3.2**2)<1e-9);
assert(S.area(atoms,0,S.spatial(atoms),S.sphere(192))<4*Math.PI*3.2**2);
assert.equal(S.sequenceCheck(atoms,'C'),true);assert.equal(S.sequenceCheck(atoms,'M'),false);
let t=S.analyze(atoms,192);assert.equal(t.residues.length,1);assert(t.residues[0].targetArea>0&&t.residues[0].targetFraction<=1);assert(t.residues[0].area>=t.residues[0].targetArea);
assert.equal(D.rows.length,20429);assert.equal(Object.keys(F.accessions).length,980);assert.equal(new Set(D.rows.map(r=>r[0])).size,D.rows.length);
let q=D.rows.find(r=>r[0]==='Q13224'),z=R.summarize(D.rows,q,'halfLife',{ratio:2,exclude:true});assert(z.n>100&&z.p>=0&&z.p<=100);assert(R.join(D.rows,q,{ratio:2,exclude:true}).every(r=>r[0]!==q[0]&&!r[6]&&r[1]>=q[1]/2&&r[1]<=q[1]*2));
assert.equal(R.summarize(D.rows,q,'halfLife',{ratio:1,exclude:true}).p,null);
assert.equal(F.accessions.Q13224.sequence.length,1484);
console.log('Solvent area geometry, exact sequence gate, 20,429 reference accessions, reference matching and percentile holds passed.')
const SR=require('./splice-perturbation-reference.json');
assert.equal(SR.cellLines.K562.rows.length,10602);assert.equal(SR.cellLines.HepG2.rows.length,11346);for(const cell of Object.values(SR.cellLines))for(const r of cell.rows){assert(r[1]>=r[2]);assert.equal(Object.values(r[4]).reduce((s,x)=>s+x[0],0),r[1]);assert.equal(Object.values(r[4]).reduce((s,x)=>s+x[1],0),r[2]);}
const cloud=Array.from({length:38},(_,i)=>({x:Math.sin(i*3)*9,y:Math.cos(i)*7,z:Math.sin(i)*5,rad:3.1}));
const points=S.sphere(96),grid=S.spatial(cloud);for(let i=0;i<cloud.length;i++)assert(Math.abs(S.area(cloud,i,grid,points)-S.area(cloud,i,()=>cloud.map((x,j)=>j),points))<1e-9);
console.log('rMATS reference rows and spatial-neighbor vs brute-force SASA passed.');
