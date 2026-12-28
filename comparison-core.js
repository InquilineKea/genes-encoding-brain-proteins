(function(root){'use strict';
const metrics={
halfLife:['Mean neuronal half-life','days','Measured human iPSC-neuron dSILAC mean half-life.',3.3126997657,7.4585323593],
corticalHalfLife:['Cortical neuronal half-life','days','Measured human iPSC-derived cortical neurons.'],
motorHalfLife:['Motor neuronal half-life','days','Measured human iPSC-derived motor neurons.'],
turnoverRate:['Mean first-order turnover rate','day⁻¹','Model-derived ln(2)/mean half-life; not arithmetic mean of condition rates.'],
corticalRate:['Cortical first-order rate','day⁻¹','ln(2)/cortical half-life.'],
motorRate:['Motor first-order rate','day⁻¹','ln(2)/motor half-life.'],
conditionLog2Ratio:['Motor/cortical half-life contrast','log₂ ratio','Positive means slower motor-neuron turnover; negative means slower cortical-neuron turnover.',0],
turnoverPct:['Measured turnover percentile','percentile','Measured dSILAC half-life cohort rank; higher = slower turnover.',50,90],
sulfurPct:['Sulfur-residue composition percentile','percentile','Percentile of (Cys+Met)/length across reviewed human sequences, not oxidative damage.',50,75],
trpPct:['Tryptophan composition percentile','percentile','Trp fraction percentile over reviewed human sequences; not damage.',50,75],
sulfurFraction:['Cys + Met sequence fraction','% residues','Composition only; no solvent accessibility or ROS model.'],
aaLength:['Protein length','amino acids','Exact reviewed canonical accession; alternate proteins not collapsed.'],
massKda:['Protein mass','kDa','Reviewed canonical protein theoretical mass.'],
canonicalExons:['Representative transcript exon count','exons','MANE Select when available, otherwise labeled representative transcript.'],
codingTranscripts:['Annotated coding transcripts','transcripts','GENCODE v49 coding isoforms; not measured abundance or splice sensitivity.'],
extraJunctions:['Additional annotated junctions','junctions','Distinct junctions outside representative transcript; not aberrant junctions.'],
extraDonors:['Additional annotated donor sites','sites','Annotated donors outside representative transcript.'],
extraAcceptors:['Additional annotated acceptor sites','sites','Annotated acceptors outside representative transcript.'],
junctionPct:['Additional junction percentile','percentile','GENCODE whole protein-coding gene reference percentile.',50,90],
transcriptPct:['Coding transcript percentile','percentile','GENCODE whole protein-coding gene reference percentile.',50,90],
lengthPct:['Protein length percentile','percentile','Reviewed human canonical protein length reference percentile.',50,90],
srsf1Sig:['SRSF1 significant event count','events','Across K562 and HepG2, FDR ≤.05 and |ΔPSI|≥10 pp. Not direct binding; event counts not independent.'],
srsf1Tested:['SRSF1 tested event count','events','Number of matched rMATS events, across both cell lines.'],
srsf1Max:['Largest significant |ΔPSI|','percentage points','Among significant ENCODE SRSF1 knockdown events only; untested/no hit are not zero.'],
k562MatchedPct:['K562 matched SRSF1 response percentile','percentile','Observed passing rMATS row fraction relative to non-atlas K562 genes with 0.5–2× tested rows; not neural fragility.',50],
hepg2MatchedPct:['HepG2 matched SRSF1 response percentile','percentile','Observed passing rMATS row fraction relative to non-atlas HepG2 genes with 0.5–2× tested rows; not neural fragility.',50],
k562Sig:['K562 SRSF1 significant events','events','K562-only rMATS evidence.'],
hepg2Sig:['HepG2 SRSF1 significant events','events','HepG2-only rMATS evidence.'],
brainE:['Brain cis-eQTL tissue count','tissues','GTEx v10 significant eGene status, 13 surveyed adult CNS regions; not effect magnitude.'],
brainS:['Brain cis-sQTL tissue count','tissues','GTEx v10 significant sGene status, 13 surveyed adult CNS regions; not effect magnitude.'],
se:['Brain-linked super-enhancer intervals','source intervals','Distinct dbSUPER intervals linked by source rules; not causal targets.'],
complexCount:['Curated complex records','records','Complex Portal parent-accession records, including reconstruction; unknown if no matched record.'],
physicalCount:['Physically supported complex records','records','Complex Portal ECO physical interaction evidence; not independent interventions.'],
maxDistinct:['Largest distinct protein assembly','protein types','Maximum distinct canonical protein accession count across matched curated complexes.'],
maxPdbProteinChains:['Largest deposited protein chain count','chains','Representative exact-parent-accession PDB assembly, including accessory or split construct chains; not native stoichiometry.'],
maxKnownMassKda:['Largest canonical protein-only assembly mass','kDa','Theoretical sum only when complete exact canonical protein copies are known; excludes RNA, ligands, processing.'],
maxKnownCopies:['Largest known protein copy count','protein copies','Maximum source-reported expanded protein stoichiometry; unknown multiplicities omitted.'],
coMembers:['Unique curated complex co-members','proteins','Distinct co-members across curated complexes, not direct interaction edges.'],
physicalCoMembers:['Physical-record co-members','proteins','Co-members in physically supported complex records; not proof of pairwise binding.'],
reactomeCount:['Exact Reactome pathway memberships','pathways','Annotated accession membership across pathway levels; source coverage and nested terms influence counts.'],
activationTF:['TFs with activation reference','TFs','Number of curated TFs with explicit signed activation references; not strength.'],
harOverlap:['HAR overlap records (two datasets)','overlaps','Sum of gene-overlap records across two HAR datasets; may overlap one another, not unique events or target evidence.'],
chimpIdentity:['Chimpanzee ortholog identity','%','Ensembl high-confidence one-to-one protein sequence identity.'],
gorillaIdentity:['Gorilla ortholog identity','%','Ensembl high-confidence one-to-one protein sequence identity.'],
macaqueIdentity:['Macaque ortholog identity','%','Ensembl high-confidence one-to-one protein sequence identity.'],
mouseIdentity:['Mouse ortholog identity','%','Ensembl high-confidence one-to-one protein sequence identity.'],
chimpOmega:['Human–chimp pairwise dN/dS','ω','Conservative pairwise NG86 estimate where valid; not human-lineage rate.'],
macaqueOmega:['Human–macaque pairwise dN/dS','ω','Conservative pairwise NG86 estimate where valid.'],
mouseOmega:['Human–mouse pairwise dN/dS','ω','Conservative pairwise NG86 estimate where valid.'],
prenatalMedian:['Prenatal cortex RNA summary','RPKM','Median of available donor-balanced prenatal stage medians; no pooling of donors.'],
postnatalMedian:['Postnatal cortex RNA summary','RPKM','Median of available donor-balanced postnatal stage medians.'],
adultRpkm:['Adult cortex RNA median','RPKM','Donor-balanced adult cortical RNA stage median; not protein abundance.']
};
const coverageNames={sequence:'Reviewed protein',architecture:'Gene architecture',turnover:'Measured turnover',oxidation:'Sequence oxidation',srsf1:'SRSF1 tested',regulation:'Regulatory evidence',evolution:'Ortholog comparison',development:'BrainSpan RNA',localization:'Localization terms'};
const locNames={nucleus:'Nucleus',soma:'Cytosol / cytoplasm',mito:'Mitochondria',er:'ER / Golgi',membrane:'Cell membrane',dendrite:'Dendrite / spine',axon:'Axon / presynapse',endo:'Endosome / lysosome',outside:'Extracellular'};
const cohortNames={original:'Original studies','eas-core':'EAS core','eas-extended':'EAS extended',global:'Measured cognition 2018',context:'Mechanistic reference'};
const finite=x=>typeof x==='number'&&Number.isFinite(x);
const filter=(entries,{cohort='all',loc='all',require='none',query=''}={})=>entries.filter(([g,z])=>{
 let v=z.metrics,c=z.coverage,d=z.details,t=query.trim().toLowerCase();
 if(cohort!=='all'&&!z.cohorts.includes(cohort))return false;
 if(loc!=='all'&&!(d.loc?.[loc]>0))return false;
 if(t&&!g.toLowerCase().includes(t)&&!z.name.toLowerCase().includes(t))return false;
 return require==='none'||require==='turnoverOx'&&c.turnover&&c.oxidation||require==='srsf1'&&c.srsf1||require==='srsf1hit'&&v.srsf1Sig>0||require==='regEvo'&&c.regulation&&c.evolution||require==='slowRich'&&v.turnoverPct>=90&&v.sulfurPct>=75||require==='all'&&Object.values(c).every(Boolean);
});
const eligible=(entries,x,y,lx,ly)=>entries.filter(([g,z])=>finite(z.metrics[x])&&finite(z.metrics[y])&&(!lx||z.metrics[x]>0)&&(!ly||z.metrics[y]>0));
const rank=(entries,k,dir='desc')=>entries.slice().sort((a,b)=>{let x=a[1].metrics[k],y=b[1].metrics[k];return (!finite(x)-!finite(y))||(finite(x)&&finite(y)?(dir==='asc'?x-y:y-x):0)||a[0].localeCompare(b[0])});
const percentile=(xs,p)=>{if(!xs.length)return null;let a=xs.slice().sort((x,y)=>x-y),i=(a.length-1)*p;return a[Math.floor(i)]+(a[Math.ceil(i)]-a[Math.floor(i)])*(i-Math.floor(i))};
const csv=(entries)=>{let columns=Object.keys(metrics),cov=Object.keys(coverageNames),q=x=>'"'+String(x??'').replace(/"/g,'""')+'"';return [['symbol','accession','anchor','held_layers','cohorts',...columns,...cov],...entries.map(([g,z])=>[g,z.accession,z.anchor,z.held.join(';'),z.cohorts.join(';'),...columns.map(k=>finite(z.metrics[k])?z.metrics[k]:''),...cov.map(k=>z.coverage[k]?1:0)])].map(r=>r.map(q).join(',')).join('\r\n')};
root.CompareCore={metrics,coverageNames,locNames,cohortNames,finite,filter,eligible,rank,percentile,csv};
if(typeof module!=='undefined')module.exports=root.CompareCore;
})(typeof window!=='undefined'?window:globalThis);
