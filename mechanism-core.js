(function(root){'use strict';
const tiers={
 A0:['A0 · Human dosage bridge','Observed direct rare gene evidence, plus gene-dosage experiment with cognitive behavior and molecular/neural data.'],
 A1:['A1 · Rare-gene experimental bridge','Direct rare gene association plus reviewed gene-specific neural perturbation with cognitive behavior.'],
 A2:['A2 · Common-gene circuit bridge','Significant common gene-based study, intelligence-tagged human neuronal correlation and reviewed gene-specific neural/cognitive intervention.'],
 B1:['B1 · Rare gene with molecular mechanism','Direct rare association plus neuronal perturbation or clinical and molecular biochemistry; cognitive behavioral bridge remains unproven.'],
 B2:['B2 · Human neuronal + intervention','Common gene association, intelligence-tagged human neuronal correlation and gene-specific neural experiment, without cognitive behavioral bridge.'],
 B3:['B3 · Mechanistic candidate, human link weaker','Reviewed neuronal perturbation and combined/imputed, common-gene or intelligence-tagged cellular association; no qualifying A/B1/B2 link.'],
 C1:['C1 · Direct rare genetic anchor','Human direct rare gene evidence, but selected primary mechanistic review does not yet establish a neural/behavioral bridge.'],
 C2:['C2 · Human genetic + cellular correlation','Common gene-based evidence and intelligence-tagged neuronal measurements; perturbation mechanism not yet established in selected review.'],
 D1:['D1 · Human statistical gene association','Common gene-based test or combined/imputed rare burden; not a demonstrated causal mechanism.'],
 D2:['D2 · Domain / locus / neuron lead','Direct child-domain test, mapped locus, or intelligence-tagged human expression correlation; causal gene and general cognitive mediation unresolved.'],
 E:['E · Molecular context / other source','Mechanistic companion, exploratory/clinical/EA-only source, or no verified direct cognitive association in captured data.']
};
const lanes={rareDirect:'Direct rare',rareCombined:'Combined-only rare',commonGene:'Common gene',patchIntelligence:'Intelligence-tagged Patch-seq',neuralPerturbation:'Neural perturbation',animalBehavior:'Model cognitive behavior',clinical:'Clinical context',domainGene:'Direct child-domain gene',functionalGO:'Experimental GO'};
const order=Object.keys(tiers);
function filter(entries,{route='priority',query='',direct=false}={}){
 let q=query.trim().toLowerCase();return entries.filter(([g,z])=>{if(q&&!g.toLowerCase().includes(q)&&!z.name.toLowerCase().includes(q))return false;if(direct&&!z.lanes.rareDirect&&!z.lanes.commonGene)return false;return route==='all'||route==='priority'&&/^[ABC]/.test(z.tier)||route==='domain'&&z.lanes.domainGene||z.tier.startsWith(route)}).sort((a,b)=>order.indexOf(a[1].tier)-order.indexOf(b[1].tier)||a[0].localeCompare(b[0]))}
function csv(entries){let keys=Object.keys(lanes),q=x=>'"'+String(x??'').replace(/"/g,'""')+'"';return [['gene','tier',...keys,'primary_review_source_ids','curated_complex_count','physical_complex_count','max_known_protein_copies','max_distinct_proteins','exact_pdb_count','homolog_example_count','max_deposited_protein_chain_count'],...entries.map(([g,z])=>[g,z.tier,...keys.map(k=>z.lanes[k]===null?'not assessed':z.lanes[k]?'present':'not in source'),z.mechanism?.studies.map(s=>s.id).join(';')||'',z.assemblies?.complexCount,z.assemblies?.physicalCount,z.assemblies?.maxKnownCopies,z.assemblies?.maxDistinct,z.assemblies?.exactPdbCount,z.assemblies?.homologExampleCount,z.assemblies?.maxPdbProteinChains])].map(r=>r.map(q).join(',')).join('\r\n')}
root.MechanismCore={tiers,lanes,filter,csv,order};if(typeof module!=='undefined')module.exports=root.MechanismCore;
})(typeof window!=='undefined'?window:globalThis);
