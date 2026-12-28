(function(root){'use strict';
const finite=x=>typeof x==='number'&&Number.isFinite(x), keys=['nucleus','soma','mito','er','membrane','dendrite','axon','endo','outside'];
const accessors={sulfurFraction:r=>100*r[2]/r[1],trpFraction:r=>100*r[3]/r[1],halfLife:r=>r[7],corticalHalfLife:r=>r[8],motorHalfLife:r=>r[9],aaLength:r=>r[1]};
function quantile(x,q){if(!x.length)return null;let a=x.slice().sort((a,b)=>a-b),i=(a.length-1)*q;return a[Math.floor(i)]+(a[Math.ceil(i)]-a[Math.floor(i)])*(i-Math.floor(i))}
function join(rows,target,{ratio=2,location='none',exclude=true}={}){
 if(!target||!finite(target[1])||target[1]<=0)return [];
 let l=target[1],bits=target[4],chosen=keys.indexOf(location);
 // A requested shared localization must be annotated on the target, not assumed.
 if(location==='shared'&&!bits||chosen>=0&&!(bits&(1<<chosen)))return [];
 return rows.filter(r=>r[0]!==target[0]&&(!exclude||!r[6])&&r[1]>=l/ratio&&r[1]<=l*ratio&&(location==='none'||location==='shared'&&(r[4]&bits)!==0||chosen>=0&&(r[4]&(1<<chosen))!==0));
}
function summarize(rows,target,k,opts={}){
 const sample=join(rows,target,opts),f=accessors[k],x=target&&f?f(target):null,vals=f?sample.map(f).filter(finite):[];
 const below=finite(x)?vals.filter(y=>y<x).length:null,ties=finite(x)?vals.filter(y=>y===x).length:null;
 return {x:finite(x)?x:null,n:vals.length,eligible:sample.length,q10:quantile(vals,.1),q25:quantile(vals,.25),q50:quantile(vals,.5),q75:quantile(vals,.75),q90:quantile(vals,.9),p:vals.length>=30&&finite(x)?100*(below+.5*ties)/vals.length:null};
}
const core={accessors,keys,quantile,join,summarize};root.ReferenceCore=core;if(typeof module!=='undefined')module.exports=core;
})(typeof window!=='undefined'?window:globalThis)
