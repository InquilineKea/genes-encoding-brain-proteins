/* Linear steady-state passive dendritic tree. Geometry is synthetic; never inferred from genes. */
(function(g){'use strict';
function makeTree(depth,length,radius,p){const nodes=[{x:0,y:0,parent:-1,r:10}],edges=[];function rec(parent,a,L,r,d){let q=nodes[parent],i=nodes.length,x=q.x+Math.cos(a)*L,y=q.y+Math.sin(a)*L;nodes.push({x,y,parent,r,depth:d});edges.push({i,parent,L,r});if(d<depth){let off=.43+.08*d,rc=r*Math.pow(2,-1/p);rec(i,a-off,L*.74,rc,d+1);rec(i,a+off,L*.74,rc,d+1)}}rec(0,-Math.PI/2,length,radius,0);for(let a of [.18,Math.PI-.18,.8,Math.PI-.8])rec(0,a,length*.72,radius*.8,0);let parentSet=new Set(nodes.slice(1).map(n=>n.parent)),tips=nodes.map((n,i)=>i).filter(i=>!parentSet.has(i));return {nodes,edges,tips}}
function solve(t,ra,rm,site,pA=1){let n=t.nodes.length,diag=new Float64Array(n),rhs=new Float64Array(n),leak=new Float64Array(n),ag=new Float64Array(n),x=new Float64Array(n),orig=new Float64Array(n);leak[0]=4*Math.PI*(t.nodes[0].r*1e-4)**2/rm;
for(let q of t.edges){let L=q.L*1e-4,r=q.r*1e-4,g=Math.PI*r*r/(ra*L),mem=2*Math.PI*r*L/rm;ag[q.i]=g;leak[q.i]+=mem/2;leak[q.parent]+=mem/2;diag[q.i]+=g;diag[q.parent]+=g}
for(let i=0;i<n;i++)diag[i]+=leak[i];orig.set(diag);rhs[site]=pA*1e-12;
for(let i=n-1;i>0;i--){let p=t.nodes[i].parent,g=ag[i];diag[p]-=g*g/diag[i];rhs[p]+=g*rhs[i]/diag[i]}
x[0]=rhs[0]/diag[0];for(let i=1;i<n;i++){let p=t.nodes[i].parent;x[i]=(rhs[i]+ag[i]*x[p])/diag[i]}
let residual=Array.from(x,(v,i)=>v*orig[i]);for(let q of t.edges){residual[q.i]-=ag[q.i]*x[q.parent];residual[q.parent]-=ag[q.i]*x[q.i]}residual[site]-=pA*1e-12;
let closure=x.reduce((s,v,i)=>s+v*leak[i],0)/(pA*1e-12),maxResidual=Math.max(...residual.map(Math.abs))/(pA*1e-12);return {voltage:Array.from(x,v=>v*1e3),closure,maxResidual,site,soma:x[0]*1e3,input:x[site]*1e3,transfer:x[0]/x[site],Rin:x[site]/(pA*1e-12)/1e6}}
const api={makeTree,solve};if(typeof module!=='undefined'&&module.exports)module.exports=api;g.CableCore=api;
})(globalThis)
