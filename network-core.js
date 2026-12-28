(function(root){'use strict';
const kinds={physical:'Physical-evidence complex',otherComplex:'Other curated complex',reactome:'Reactome membership'};
const tiers={A0:'Human dosage bridge',A1:'Rare-gene experimental bridge',A2:'Common-gene circuit bridge',B1:'Rare molecular lead',B2:'Human neuronal + perturbation',B3:'Mechanistic candidate',C1:'Direct rare genetic anchor',C2:'Genetic + cellular correlation',D1:'Human statistical gene association',D2:'Domain / locus / cellular lead',E:'Context / other source'};
const defaults={physical:true,otherComplex:false,reactome:true,curated:true,maxSize:20,scope:'all'};
function build(data,opts={}){
 const o={...defaults,...opts},events={},index={};
 for(const [id,e] of Object.entries(data.events)){
  if(!o[e.kind])continue;
  let mapped=Object.keys(e.members).filter(g=>e.kind!=='reactome'||!o.curated||e.members[g].includes('TAS'));
  // Size cap on retained exact atlas members, before study/cohort filters.
  if(e.kind==='reactome'&&mapped.length>o.maxSize)continue;
  let members=mapped.filter(g=>o.scope==='all'||data.nodes[g].cohorts.some(c=>c===o.scope)||o.scope==='priority'&&/^[ABC]/.test(data.nodes[g].tier));
  if(!members.length)continue;
  events[id]={...e,mappedCount:mapped.length,retained:members};
  members.forEach(g=>(index[g]??=[]).push(id));
 }
 for(let ids of Object.values(index))ids.sort((a,b)=>Object.keys(kinds).indexOf(events[a].kind)-Object.keys(kinds).indexOf(events[b].kind)||events[a].mappedCount-events[b].mappedCount||a.localeCompare(b));
 return {events,index};
}
function neighbors(graph,g){
 const out={};
 for(let id of graph.index[g]||[]){let e=graph.events[id];for(let n of e.retained){if(n===g)continue;let v=out[n]??={gene:n,physical:0,otherComplex:0,reactome:0,events:[]};v[e.kind]++;v.events.push(id)}}
 return Object.values(out).sort((a,b)=>b.physical-a.physical||b.otherComplex-a.otherComplex||b.reactome-a.reactome||a.gene.localeCompare(b.gene));
}
function path(graph,source,target,maxHops=3){
 // Traverse event hyperedges, never calculate a protein contact or causal edge.
 if(source===target)return [{type:'gene',id:source}];
 let prev=new Map([[source,null]]),q=[[source,0]],seenEvents=new Set;
 for(let i=0;i<q.length;i++){
  let [g,h]=q[i];if(h>=maxHops)continue;
  for(let id of graph.index[g]||[]){
   if(seenEvents.has(id))continue;seenEvents.add(id);
   for(let n of graph.events[id].retained){
    if(prev.has(n))continue;
    prev.set(n,{g,id});if(n===target){let p=[{type:'gene',id:n}],cur=n;while(prev.get(cur)){let {g,id}=prev.get(cur);p.push({type:'event',id},{type:'gene',id:g});cur=g}return p.reverse()}
    q.push([n,h+1]);
   }
  }
 }
 return null;
}
function summary(data,graph){let m={physical:0,otherComplex:0,reactome:0,edges:0,genes:0};for(let e of Object.values(graph.events))m[e.kind]++;m.genes=Object.values(graph.index).length;m.mapped=Object.values(graph.events).reduce((s,e)=>s+e.retained.length,0);return m}
root.NetworkCore={kinds,tiers,defaults,build,neighbors,path,summary};if(typeof module!=='undefined')module.exports=root.NetworkCore;
})(typeof window!=='undefined'?window:globalThis);
