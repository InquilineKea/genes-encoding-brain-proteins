(function(root,factory){const api=factory();if(typeof module!=="undefined"&&module.exports)module.exports=api;else root.PathwayCore=api})(globalThis,function(){
"use strict";
function qualifies(x,gene,ev){if(!x)return false;const go=x.go||[],r=x.reactome||[];if(ev==="reactome")return r.length>0;if(ev==="both")return go.length>0&&r.length>0;if(ev==="experimental")return gene.go.some(g=>go.includes(g.id)&&g.experimental);return go.length>0||r.length>0}
function members(p,m,roster,ev="any"){const keep=new Set(roster);return Object.entries(m.members).filter(([g,x])=>keep.has(g)&&qualifies(x,p.genes[g],ev)).map(([g])=>g).sort()}
function jaccard(a,b){const A=new Set(a),B=new Set(b),inter=[...A].filter(x=>B.has(x)),union=new Set([...A,...B]);return {n:inter.length,total:union.size,ratio:union.size?inter.length/union.size:null,genes:inter.sort()}}
function validCell(q,min=1){return Array.isArray(q)&&q[3]>=min&&Number.isFinite(q[0])}
function series(d,gene,reg){return d.genes[gene]?.regions[reg]||d.stages.map(()=>null)}
function scale(v,kind,max){if(!Number.isFinite(v))return null;if(kind==="raw")return v;if(kind==="rel")return max>0?v/max:0;return Math.log2(1+v)}
function peak(a,min=1){let i=-1;for(let j=0;j<a.length;j++)if(validCell(a[j],min)&&(i<0||a[j][0]>a[i][0]))i=j;return i<0?null:{index:i,value:a[i][0],donors:a[i][3]}}
function earlyAdult(a,min=1){if(!validCell(a[0],min)||!validCell(a.at(-1),min))return null;return Math.log2((a.at(-1)[0]+.1)/(a[0][0]+.1))}
function csv(rows){return rows.map(r=>r.map(x=>'"'+String(x??"").replace(/"/g,'""')+'"').join(",")).join("\n")}
return {qualifies,members,jaccard,validCell,series,scale,peak,earlyAdult,csv};
});
