(function(root,factory){const api=factory();if(typeof module!=="undefined"&&module.exports)module.exports=api;else root.CognitionCore=api})(globalThis,function(){
"use strict";
const laneMap={core:new Set(["gws","gene"]),gws:new Set(["gws"]),gene:new Set(["gene"]),twas:new Set(["twas"]),other:new Set(["supplement","mapped","targeted","suggestive","abstract"])};
function domain(st,d){return d==="all"||d==="nonclinical"&&st.domain!=="clinical"||st.domain===d}
function select(D,{domain:dom="nonclinical",study="all",lane="core",q=""}={}){
 const by=new Map(D.studies.map(s=>[s.id,s]));q=q.trim().toLowerCase();
 return [...D.variants.map(r=>({...r,record:"variant",symbols:r.genes})),...D.geneTests.map(r=>({...r,record:"gene",symbols:[r.gene]}))].filter(r=>domain(by.get(r.study),dom)&&(study==="all"||r.study===study)&&(lane==="all"||laneMap[lane]?.has(r.tier))&&(!q||[r.study,r.phenotype,r.snp,r.method,r.kind,...r.symbols].join(" ").toLowerCase().includes(q))).sort((a,b)=>(a.p??Infinity)-(b.p??Infinity));
}
function overlap(a,b){let s=new Set(b);return [...new Set(a)].filter(x=>s.has(x)).sort()}
function power(N,p,z=5.451+0.8416){return p>0&&p<1&&N>0?z/Math.sqrt(2*N*p*(1-p)):null}
function formatCSV(rows){return rows.map(row=>row.map(x=>'"'+String(x??"").replace(/"/g,'""')+'"').join(',')).join('\n')}
return {domain,select,overlap,power,formatCSV};
});
