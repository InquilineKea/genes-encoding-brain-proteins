"""Bounded RCSB metadata retrieval for explicitly selected experimentally determined assemblies."""
import json,sys,urllib.request,concurrent.futures as cf,re
from pathlib import Path
p=Path(sys.argv[1]);p.mkdir(exist_ok=True)
# Representative structure, assembly 1. A biological assembly contains modeled constructs
# and accessory proteins; native physiological complexes may not have this exact composition.
examples={
 '8X90':('CACNA1A','Three distinct precursor gene products in this CaV2.1 assembly, including auxiliary β and α2δ. α2δ may be processed into linked α2 and δ moieties; chain count and mature polypeptide labels are different.'),
 '6V22':('KCNMA1','BK channel α4 plus β4 auxiliary subunits; a hetero-octamer.'),
 '10AD':('KCNMA1','Four copies of BK alpha in a ligand-bound experimental state.'),
 '9II3':('GRM3','Source paper receptor:arrestin 2:1 core; deposited assembly also includes a structural accessory entity. Do not count the entire deposited assembly as a trimer.'),
 '9II2':('GRM3','Source paper receptor:arrestin 2:2 core; deposited assembly includes accessory entity copies.'),
 '8JD3':('GRM3','Metabotropic mGlu2–mGlu3 heterodimer plus heterotrimeric Gi. Engineered receptor constructs and reporting of distinct entities must be distinguished from native stoichiometry.'),
 '7WIH':('GRM3','Two mGlu3 protomers in an activated ligand-bound state.'),
 '6MDN':('NSF','NSF/SNAP/SNARE 20S disassembly supercomplex. Experimental constructs from nonhuman species; homologous mechanistic example, not an exact human structure.'),
 '5A3P':('KDM5B','Experimentally determined catalytic-domain construct, not full-length KDM5B nor a stable multiprotein assembly.'),
 '7EU8':('GRIN2B','GluN1/GluN2B receptor heterotetramer, with distinct receptor subunit classes.'),
 '5UOW':('GRIN2B','Triheteromeric receptor core is a tetramer with three distinct subunit types; structural Fab chains are additional deposited entities.'),
 '9CRV':('GABRA2','Receptor core contains five subunits; additional structural accessory entities appear in the deposited assembly.'),
 '6MSB':('','Substrate-engaged human 26S proteasome; large protein machine; substrate or accessory chains may be included.'),
 '6QW6':('','Human spliceosomal tri-snRNP, a ribonucleoprotein machinery, not a simple protein trimer.'),
 '1GP2':('','Classical Giαβγ experimental heterotrimer from rat/bovine homologues.'),
 '3HD7':('','Rat neuronal SNARE structural construct; SNAP25 represented in pieces, so deposited chain number need not equal native protein molecule count.'),
 '7BV6':('','Autophagic SNARE complex example; STX17, SNAP29 and VAMP8, compare curated CPX-25782.'),
 '8FD7':('CACNA1C','Human CaV1.2 with its CaVβ3/CaVα2δ-1 auxiliary proteins. Ligand-bound experimental state.')
}
def fetch(path):
 f=p/(path.replace('/','_')+'.json')
 if f.exists():return json.loads(f.read_text())
 url='https://data.rcsb.org/rest/v1/core/'+path
 with urllib.request.urlopen(url,timeout=15) as r:x=json.load(r)
 f.write_text(json.dumps(x,separators=(',',':')));return x
def run(pid):
 e=fetch('entry/'+pid);a=fetch('assembly/'+pid+'/1')
 x=e['rcsb_entry_container_identifiers'];info=a['rcsb_assembly_info'];gen=a['pdbx_struct_assembly_gen'];entities=[]
 # Selected assemblies use simple operators. Count copies per entity from assembly asym IDs;
 # if transform expression differs from identity-only, leave counts held rather than guessing.
 simple=all(z['oper_expression']=='1' for z in gen)
 asym=[v for z in gen for v in z['asym_id_list']]
 for eid in x['polymer_entity_ids']:
  y=fetch('polymer_entity/'+pid+'/'+eid);i=y['rcsb_polymer_entity_container_identifiers'];ep=y['entity_poly'];src=y.get('rcsb_entity_source_organism',[])
  chains=[c for c in i['asym_ids'] if c in asym];auth=[h for c,h in zip(i['asym_ids'],i['auth_asym_ids']) if c in chains]
  org=[{'taxonomy':v.get('ncbi_taxonomy_id'),'name':v.get('ncbi_scientific_name')} for v in src]
  refs=[{'accession':v.get('database_accession'),'coverage':v.get('reference_sequence_coverage'),'entityCoverage':v.get('entity_sequence_coverage')} for v in i.get('reference_sequence_identifiers',[]) if v.get('database_name')=='UniProt']
  symbols=sorted(set(v.get('gene_name') for v in y.get('rcsb_entity_source_organism',[]) if isinstance(v.get('gene_name'),str)))
  entities.append({'id':eid,'name':y['rcsb_polymer_entity'].get('pdbx_description'),'type':ep.get('type'),'length':ep.get('rcsb_sample_sequence_length'),'chains':chains,'authorChains':auth,'instances':len(chains) if simple else None,'sourceOrganisms':org,'uniprot':refs,'symbols':symbols})
 sym=a.get('rcsb_struct_symmetry',[])
 row={'id':pid,'assembly':1,'title':e['struct']['title'],'selectionGene':examples[pid][0],'context':examples[pid][1],'method':e['exptl'][0].get('method'),'resolution':e['rcsb_entry_info'].get('resolution_combined'),'citation':e.get('rcsb_primary_citation',{}).get('pdbx_database_id_DOI'),'pubmed':x.get('pubmed_id'),'assemblyDetails':a.get('pdbx_struct_assembly',{}),'atomCount':info.get('atom_count'),'proteinCount':info.get('polymer_entity_instance_count_protein'),'proteinEntities':info.get('polymer_entity_count_protein'),'polymerCount':info.get('polymer_entity_instance_count'),'interfaceCount':info.get('num_protein_interface_entities'),'weightKda':info.get('formula_weight'),'symmetry':sym[0].get('symbol') if sym else None,'stoichiometry':sym[0].get('stoichiometry') if sym else None,'simpleOperators':simple,'entities':entities}
 assert not simple or sum(x['instances'] for x in entities if x['type']=='polypeptide(L)')==row['proteinCount'] or row['proteinCount'] is None,(pid,entities,row['proteinCount'])
 return row
out=[]
with cf.ThreadPoolExecutor(max_workers=4) as ex:
 for f in cf.as_completed([ex.submit(run,id) for id in examples]):
  try:r=f.result();out.append(r);print(r['id'],r['proteinCount'],r['proteinEntities'],flush=True)
  except Exception as e:print('held',str(e)[:220],flush=True)
assert len(out)>=12
Path('complex-structures.json').write_text(json.dumps({'source':'https://data.rcsb.org/','coordinateTemplate':'https://files.rcsb.org/download/{id}-assembly1.cif','structures':sorted(out,key=lambda r:list(examples).index(r['id']))},ensure_ascii=False,separators=(',',':')))
print('verified structures',len(out),flush=True)
