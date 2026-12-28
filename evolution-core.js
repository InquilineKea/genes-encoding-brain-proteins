(function(root,factory){const api=factory();if(typeof module!=="undefined"&&module.exports)module.exports=api;else root.EvolutionCore=api})(globalThis,function(){
'use strict';
const only=(r,s)=>{const a=r?.homology?.[s]||[];return a.length===1&&a[0].type==='ortholog_one2one'?a[0]:null};
function metric(r,s,m){let h=only(r,s);if(!h||h.confidence!==1)return null;let v=m==='humanIdentity'?h.humanIdentity:(Number.isFinite(h.estimate?.omega)?h.estimate[m]:null);return Number.isFinite(v)?v:null}
function quantile(a,q){if(!a.length)return null;let i=(a.length-1)*q,l=Math.floor(i),t=i-l;return a[l]+(a[Math.min(l+1,a.length-1)]-a[l])*t}
function percentile(a,x){if(!a.length||!Number.isFinite(x))return null;let lower=0,equal=0;for(let v of a){if(v<x)lower++;else if(v===x)equal++}return 100*(lower+.5*equal)/a.length}
function histogram(a,bins=24,min=null,max=null){if(!a.length)return {bins:[],min:0,max:1};min=min??Math.min(...a);max=max??Math.max(...a);if(max===min)max=min+1;let out=Array(bins).fill(0);for(let x of a){if(x<min||x>max)continue;let i=Math.min(bins-1,Math.floor((x-min)/(max-min)*bins));out[i]++}return {bins:out,min,max}}
function heatMetric(w,m){if(m==='omega')return w.omega;if(m==='aaAlignedIdentity')return Number.isFinite(w.aaAlignedIdentity)?100*w.aaAlignedIdentity:null;if(m==='synChanges'||m==='nonSynChanges')return w.alignedCodons?100*w[m]/w.alignedCodons:null;return null}
function csv(rows){return rows.map(r=>r.map(v=>'"'+String(v??'').replace(/"/g,'""')+'"').join(',')).join('\n')}
return {only,metric,quantile,percentile,histogram,heatMetric,csv};
});
