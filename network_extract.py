"""Build lossless event membership projection for molecular neighborhood explorer.

No pairwise physical contacts inferred. Excludes ambiguous or mismatched UniProt
accessions and isoform-only matches. Counts retained for audit. Sources local,
versioned public atlas extracts; no personal data or network requests.
"""
import json, hashlib, collections
from pathlib import Path
load=lambda p:json.loads(Path(p).read_text())
co=load('comparison-data.json'); me=load('mechanism-data.json'); cx=load('complex-data.json'); manifest=load('search-record-manifest.json')
a=collections.defaultdict(list)
for g,z in co['genes'].items():
    if z.get('accession'): a[z['accession']].append(g)
unique={acc: genes[0] for acc,genes in a.items() if len(genes)==1 and not co['genes'][genes[0]].get('proteinMismatch') and me['genes'][genes[0]].get('accession')==acc}
events={}
for acc,g in unique.items():
    for p in co['genes'][g]['details'].get('reactome',[]):
        event=events.setdefault(p['id'],{'name':p['name'],'kind':'reactome','members':{},'url':'https://reactome.org/content/detail/'+p['id']})
        assert event['name']==p['name'],(g,p)
        event['members'][g]=sorted(set(p['codes']))
isoform_holds=0
for p in cx['complexes']:
    known=collections.defaultdict(list)
    for z in p['proteins']:
        if z['id'] in unique: known[unique[z['id']]].append(z)
        elif z.get('base') in unique: isoform_holds+=1
    if not known: continue
    members={g:[z['n'] for z in records] for g,records in known.items()}
    events[p['id']]={'name':p['name'],'kind':'physical' if p['physical'] else 'otherComplex','members':members,'url':'https://www.ebi.ac.uk/complexportal/complex/'+p['id'],'copyCount':p['proteinCopies'],'distinctProteins':p['distinctProteins'],'mixedSpecies':p['mixedSpecies'],'evidenceCode':p['evidenceCode'],'pmids':p['pmids'],'atlasPage':manifest['complexRecords'].get(p['id'],{}).get('path'),'participants':p['proteins']}
nodes={}
for g,z in co['genes'].items():
    m=z['metrics']; d=z['details']; mz=me['genes'][g]
    nodes[g]={'name':z['name'],'accession':z['accession'],'tier':mz['tier'],'lanes':mz['lanes'],'cohorts':z['cohorts'],'held':z['held'],'graphEligible':unique.get(z['accession'])==g,'page':manifest['geneRecords'][g]['path'],'coverage':z['coverage'],'metrics':{k:m.get(k) for k in ('aaLength','corticalHalfLife','motorHalfLife','srsf1Tested','srsf1Sig','mouseIdentity','brainE','brainS')},'loc':{k:n for k,n in d.get('loc',{}).items() if n>0},'modules':d.get('modules',[])}
counts=collections.Counter(e['kind'] for e in events.values())
linked=set(g for e in events.values() for g in e['members'])
data={'meta':{'schema':'molecular-event-membership-v1','sources':{p:hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in ('comparison-data.json','mechanism-data.json','complex-data.json')},'atlasGenes':len(nodes),'eligible':len(unique),'linked':len(linked),'events':dict(counts),'ambiguousAccessions':{k:v for k,v in a.items() if len(v)>1},'isoformParticipantHolds':isoform_holds,'complexRelease':cx['meta']['release']},'nodes':nodes,'events':events}
Path('network-data.json').write_text(json.dumps(data,ensure_ascii=False,separators=(',',':')))
print(json.dumps(data['meta'],indent=2))
