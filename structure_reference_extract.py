"""Derive reference proteome rows and exact atlas sequences from already archived public sources."""
import csv,json,sys,re,collections,hashlib
from pathlib import Path
p=Path(sys.argv[1]); arch=json.load(open('architecture-data.json')); w=json.load(open('protein-workbench-data.json'))
keep={q['accession'] for g in w['genes'].values() for q in g['proteins']}
features={d['protein']['accession']:d['protein'].get('features',[]) for d in arch['records'] if d.get('protein')}
seqs={a:s for a,s in csv.reader(open(p/'seq.tsv'),delimiter='\t') if a!='Entry' and s}
turn=collections.defaultdict(list)
for d in json.load(open(p/'turnover.json')):turn[d['UniProtID']].append(d)
bins=['nuclear|nucleus|nucleolus|chromosom|chromatin','cytoplasm|cytosol|cytoplasmic|cytoskeleton','mitochondri','endoplasmic reticulum|golgi','plasma membrane|cell membrane|cell surface|basolateral|apical membrane','dendrit|postsynap|spine','axon|presynap|synaptic vesicle|bouton','endosom|lysosom|phagosome|autophago','extracellular|secreted|external side']
rows=[];ast={};
for a,s,n,l,m,fn,loc,go in csv.reader(open(p/'uniprot.tsv'),delimiter='\t'):
 if a=='Entry' or a not in seqs or len(seqs[a])!=int(l):continue
 seq=seqs[a]; locstr=(re.sub(r'\{[^{}]*\}','',loc)+'; '+go); bits=sum(1<<i for i,pattern in enumerate(bins) if re.search(pattern,locstr,re.I))
 t=turn.get(a,[])
 row=[a,int(l),seq.count('C')+seq.count('M'),seq.count('W'),bits, bool(loc or go),a in keep, t[0]['t12'] if len(t)==1 else None,t[0]['cneuron'] if len(t)==1 else None,t[0]['mneuron'] if len(t)==1 else None]
 rows.append(row)
 if a in keep:ast[a]={'sequence':seq,'features':features.get(a,[]),'name':n}
hashes={f:hashlib.sha256((p/f).read_bytes()).hexdigest() for f in ('seq.tsv','uniprot.tsv','turnover.json')}
schema={'sourceHashes':hashes,'source':'Reviewed UniProt human sequence + exact dSILAC accession join; no individual data','fields':['accession','length','sulfurCount','trpCount','compartmentBitmask','annotatedLocation','atlasAccession','halfLife','corticalHalfLife','motorHalfLife'],'locKeys':['nucleus','soma','mito','er','membrane','dendrite','axon','endo','outside']}
json.dump({'meta':schema,'rows':rows},open('protein-reference-data.json','w'),separators=(',',':'))
json.dump({'meta':{'sourceHashes':hashes,'coverage':len(ast)},'accessions':ast},open('protein-sequence-features.json','w'),separators=(',',':'))
print(len(rows),'matched sequence records,',sum(x[7] is not None for x in rows),'unique measured half-lives,',len(ast),'atlas exact sequences')
