/* Summary-statistic checks: deliberately not patient-level reanalysis. */
(function(root){'use strict';
const TDL_THRESHOLDS=Object.freeze({Intelligence:0.001,EA:0.0018,HAR:0.002});
function tdlThresholds(row){
 if(!row||!Number.isFinite(row.p))return [];
 return Object.entries(TDL_THRESHOLDS).filter(([tag])=>row.set?.includes(tag)).map(([tag,cutoff])=>({tag,cutoff,p:row.p,below:row.p<cutoff}));
}
function tdlSummary(genes){
 let tdl=genes.filter(g=>g.morph2023?.tdl),tagged=tdl.filter(g=>g.morph2023.tdl.set.includes('Intelligence'));
 let below=tagged.filter(g=>tdlThresholds(g.morph2023.tdl).find(t=>t.tag==='Intelligence')?.below);
 return {rows:tdl.length,tagged:tagged.length,below:below.length,above:tagged.length-below.length,aboveSymbols:tagged.filter(g=>!below.includes(g)).map(g=>g.symbol)};
}
function fisherCI(r,n){
 if(!(Number.isFinite(r)&&Math.abs(r)<1&&Number.isFinite(n)&&n>3))return null;
 let z=Math.atanh(r),half=1.959963984540054/Math.sqrt(n-3);
 return {r,lo:Math.tanh(z-half),hi:Math.tanh(z+half),n};
}
const MORPH_SUMMARY=[
 {study:'2018 temporal cortex · full-scale',source:'https://elifesciences.org/articles/41714/figures#fig3',subjects:25,cells:72,length:.51,branch:.46,unit:'subject-level mean',sign:'reported Pearson r'},
 {study:'2022 left MTG · verbal',source:'https://doi.org/10.1093/cercor/bhab330',subjects:13,cells:33,length:Math.sqrt(.39),branch:Math.sqrt(.33),unit:'subject-level mean',sign:'positive fitted slope in Fig. 3c; r=√(rounded R²)'},
 {study:'2022 right MTG · verbal',source:'https://doi.org/10.1093/cercor/bhab330',subjects:9,cells:30,length:Math.sqrt(.09),branch:Math.sqrt(.14),unit:'subject-level mean',sign:'positive fitted slope in Fig. 3c; r=√(rounded R²)'}
];
root.BrainEvidenceAudit={TDL_THRESHOLDS,tdlThresholds,tdlSummary,fisherCI,MORPH_SUMMARY};
if(typeof module!=='undefined')module.exports=root.BrainEvidenceAudit;
})(typeof window!=='undefined'?window:globalThis);