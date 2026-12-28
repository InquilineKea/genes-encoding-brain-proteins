"""Join curated Complex Portal human ComplexTAB, public reviewed UniProt and atlas accessions.
Expanded protein participant list is used for copy count. Unknown multiplicity is never treated as zero."""
import csv,json,collections,re,hashlib,statistics,sys,bisect
from pathlib import Path
src=Path(sys.argv[1]);atlas=json.load(open('mechanism-data.json'))['genes'];ref=json.load(open('protein-reference-data.json'))['rows'];structures=json.load(open('complex-structures.json'))['structures'];arch=json.load(open('architecture-data.json'))['records'];archBy={r['symbol']:r.get('protein') or {} for r in arch}
# Canonical reference masses from the original reviewed protein source; no isoform or processed-chain assumptions.
massSource=Path(sys.argv[2]) if len(sys.argv)>2 else Path('/tmp/protein-workbench/uniprot.tsv')
weights={r[0]:int(r[4]) for r in csv.reader(open(massSource),delimiter='\t') if r[0]!='Entry' and r[4].isdigit()}
def base(a):return a.split('-',1)[0]
def parse(raw):
 if raw=='-' or not raw:return []
 out=[]
 for q in raw.split('|'):
  m=re.fullmatch(r'(.+)\((\d+)\)',q)
  if not m:raise ValueError('Unexpected participant: '+q)
  a,n=m[1],int(m[2]);out.append({'id':a,'base':base(a),'n':n if n else None})
 return out
def classify(proteins):
 if not proteins:return 'no protein participants'
 known=all(r['n'] is not None for r in proteins);distinct=len(set(r['base'] for r in proteins))
 if not known:return 'stoichiometry unknown'
 total=sum(r['n'] for r in proteins)
 if total==1:return 'single protein'
 if distinct==1:return {2:'homodimer',3:'homotrimer',4:'homotetramer',5:'homopentamer',6:'homohexamer'}.get(total,'larger homomer')
 if total==2:return 'heterodimer'
 if total==3:return 'heterotrimer (ABC)' if distinct==3 else 'heterotrimer (A2B)'
 return {4:'heterotetramer',5:'heteropentamer',6:'heterohexamer',7:'heteroheptamer',8:'heterooctamer'}.get(total,'larger heteromer')
uni={}
for a,g,name,sub in csv.reader(open(src/'uniprot-subunit.tsv'),delimiter='\t'):
 if a!='Entry':uni[a]={'symbol':g,'name':name,'subunit':sub}
geneByAcc=collections.defaultdict(list)
for g,z in atlas.items():
 if z.get('accession'):geneByAcc[z['accession']].append(g)
rows=[];members=collections.defaultdict(list);allparts=set()
for r in csv.DictReader(open(src/'9606.tsv'),delimiter='\t'):
 assert r['Taxonomy identifier']=='9606'
 ps=parse(r['Expanded participant list']);direct=parse(r['Identifiers (and stoichiometry) of molecules in complex'])
 # Expanded list contains UniProt accessions/proteoforms (as documented); keep exact source identifiers.
 distinct=len(set(x['base'] for x in ps));copies=sum(p['n'] for p in ps) if ps and all(p['n'] is not None for p in ps) else None
 mass=sum(weights[p['id']]*p['n'] for p in ps)/1000 if copies is not None and all(p['id']==p['base'] and p['id'] in weights for p in ps) else None
 evidence=r['Evidence Code'].split('(')[0];physical=evidence=='ECO:0000353';mixed=evidence=='ECO:0005543'
 pdb=[{'id':m[0].upper(),'relation':m[1]} for m in re.findall(r'wwpdb:([0-9a-zA-Z]{4})\(([^)]+)\)',r['Cross references'])]
 pub=list(dict.fromkeys(re.findall(r'pubmed:(\d+)',r['Cross references'])))
 aid=r['#Complex ac']
 z={'id':aid,'name':r['Recommended name'],'evidenceCode':evidence,'physical':physical,'mixedSpecies':mixed,'evidence':r['Experimental evidence'] if r['Experimental evidence']!='-' else None,'proteinCopies':copies,'proteinMassKda':mass,'distinctProteins':distinct,'distinctProteoforms':len(set(x['id'] for x in ps)),'type':classify(ps),'rawParticipants':r['Identifiers (and stoichiometry) of molecules in complex'],'proteins':ps,'nonProteinOrNested':[q for q in direct if not re.fullmatch(r'[A-Z0-9]{6,10}(?:-(?:\d+|PRO_\d+))?',q['id']) or q['id'].startswith('CPX-')],'assemblyNote':r['Complex assembly'] if r['Complex assembly']!='-' else None,'pdb':pdb,'pmids':pub,'go':[x.split('(')[0] for x in r['Go Annotations'].split('|') if x.startswith('GO:')]}
 rows.append(z)
 for a in set(p['base'] for p in ps):members[a].append(z);allparts.add(a)
def stats(a):
 m=members.get(a,[]);phys=[z for z in m if z['physical']];partners=set(p['base'] for z in m for p in z['proteins'])-{a};p2=set(p['base'] for z in phys for p in z['proteins'])-{a}
 return {'complexCount':len(m),'physicalCount':len(phys),'mixedCount':sum(z['mixedSpecies'] for z in m),'knownCopyCount':sum(z['proteinCopies'] is not None for z in m),'maxDistinct':max((z['distinctProteins'] for z in m),default=None),'maxKnownCopies':max((z['proteinCopies'] for z in m if z['proteinCopies'] is not None),default=None),'maxKnownMassKda':max((z['proteinMassKda'] for z in m if z['proteinMassKda'] is not None),default=None),'maxPhysicalDistinct':max((z['distinctProteins'] for z in phys),default=None),'coMembers':len(partners),'physicalCoMembers':len(p2),'types':sorted(set(z['type'] for z in m)),'ids':sorted(z['id'] for z in m)}
# Compare only among annotated reviewed background, with full coverage reported separately.
background=[r[0] for r in ref if not r[6]];bgCovered=[a for a in background if a in members];bs=[stats(a) for a in bgCovered]
dist={k:sorted(x[k] for x in bs if x[k] is not None) for k in ['complexCount','physicalCount','maxDistinct','maxKnownCopies','maxKnownMassKda','coMembers']}
summ={}
for g,z in atlas.items():
 a=z.get('accession');s=stats(a) if a else stats('')
 if not s['complexCount']:
  # No matched curated record; no biological zero or monomer prediction.
  for k in ['complexCount','physicalCount','mixedCount','knownCopyCount','coMembers','physicalCoMembers']:s[k]=None
 s['percentiles']={k:100*(bisect.bisect_left(v,s[k])+.5*(bisect.bisect_right(v,s[k])-bisect.bisect_left(v,s[k])))/len(v) if s[k] is not None and v else None for k,v in dist.items()}
 s['sourceSubunit']=uni.get(a,{}).get('subunit') or None
 # Match exact UniProt PDB mappings separately from a curated experiment on a homolog or construct.
 ss=[{'id':r['id'],'exactAccession':any(base(q['accession'])==a for t in r['entities'] for q in t['uniprot'] if q.get('accession')),'selectedHomology':r['selectionGene']==g} for r in structures if r['selectionGene']==g or any(base(q['accession'])==a for t in r['entities'] for q in t['uniprot'] if q.get('accession'))]
 s['structures']=ss;s['exactPdbCount']=sum(x['exactAccession'] for x in ss);s['homologExampleCount']=sum(not x['exactAccession'] for x in ss);s['maxPdbProteinChains']=max((r['proteinCount'] for r in structures if any(x['id']==r['id'] and x['exactAccession'] for x in ss) and r['proteinCount'] is not None),default=None);s['accession']=a;ap=archBy.get(g,{});s['domainCount']=ap.get('domainCount') if ap.get('accession')==a else None;s['sequenceLength']=ap.get('aaLength') if ap.get('accession')==a else next((r[1] for r in ref if r[0]==a),None);s['matchedExactCount']=sum(any(p['id']==a for p in z['proteins']) for z in members.get(a,[]))
 summ[g]=s
meta={'source':'https://ftp.ebi.ac.uk/pub/databases/intact/complex/current/complextab/9606.tsv','release':json.load(open(src/'release.json'))['release_identifier'],'sourceHashes':{f:hashlib.sha256((src/f).read_bytes()).hexdigest() for f in ['9606.tsv','uniprot-subunit.tsv','release.json']},'massSourceHash':hashlib.sha256(massSource.read_bytes()).hexdigest(),'uniprotSource':'https://rest.uniprot.org/uniprotkb/stream?query=organism_id%3A9606%20AND%20reviewed%3Atrue&format=tsv&fields=accession,gene_primary,protein_name,cc_subunit','counts':{'sourceComplexes':len(rows),'physical':sum(z['physical'] for z in rows),'mixedSpecies':sum(z['mixedSpecies'] for z in rows),'knownCopies':sum(z['proteinCopies'] is not None for z in rows),'types':dict(collections.Counter(z['type'] for z in rows)),'atlasMapped':sum(s['complexCount'] is not None for s in summ.values()),'atlasPhysical':sum((s['physicalCount'] or 0)>0 for s in summ.values()),'atlasSubunitText':sum(bool(s['sourceSubunit']) for s in summ.values()),'atlasRelevantComplexes':len({k for s in summ.values() for k in s['ids']}),'backgroundTotal':len(background),'backgroundCovered':len(bgCovered),'reviewedReference':len(ref)},'background':{k:{'n':len(v),'median':statistics.median(v) if v else None,'p90':v[min(len(v)-1,int(.9*(len(v)-1)))] if v else None} for k,v in dist.items()}}
partner={a:{'symbol':uni.get(a,{}).get('symbol') or a,'name':uni.get(a,{}).get('name') or a,'atlasGenes':geneByAcc.get(a,[])} for a in allparts}
Path('complex-data.json').write_text(json.dumps({'meta':meta,'complexes':rows,'partners':partner},ensure_ascii=False,separators=(',',':')))
Path('complex-summary-data.json').write_text(json.dumps({'meta':meta,'genes':summ},ensure_ascii=False,separators=(',',':')))
print(meta['counts'])
for g in ['KDM5B','KCNMA1','CACNA1A','GRM3','NSF','GRIN2B','GABRA2','TNRC6B']:
 z=summ[g];print(g,z['complexCount'],z['physicalCount'],z['maxKnownCopies'],len(z['structures']),str(z['sourceSubunit'])[:180])
