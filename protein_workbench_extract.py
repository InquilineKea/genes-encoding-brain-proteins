"""Rebuild public protein evidence from exact source archives in a scratch directory.
No individual genotypes are used. See the output metadata for URLs/checksums.
Usage: python3 protein_workbench_extract.py /tmp/protein-workbench
"""
import csv, json, sys, tarfile, io, hashlib, math, statistics, re
from pathlib import Path
root=Path(sys.argv[1])
sha=lambda p: hashlib.sha256((root/p).read_bytes()).hexdigest()
load=lambda p:json.load(open(p))
orig=load('data.json')['genes']; path=load('pathway-data.json'); cog=load('cognition-profile-data.json'); arch=load('architecture-data.json')['records']
genes={}
def add(symbol,accession=None,name=None):
 if not symbol:return
 g=genes.setdefault(symbol,{'accessions':[]})
 if accession and accession not in g['accessions']:g['accessions'].append(accession)
 if name:g.setdefault('name',name)
for g in orig+path['contextGenes']:
 p=g.get('protein') or {}
 add(g['symbol'],p.get('accession'),p.get('name'))
 x=genes[g['symbol']]; x['localization']=p.get('annotations',[]); x['currentSymbol']=g.get('currentSymbol') or g['symbol']
for symbol,ps in cog['protein'].items():
 for p in ps:add(symbol,p['accession'],p['name'])
for g in arch:
 s=g['symbol'];add(s); x=genes[s]; x['currentSymbol']=g.get('currentSymbol') or s
 if g.get('gene'):x['ensembl']=g['gene']['id'].split('.')[0]; x['architecture']=g['gene']['metrics']; x['transcript']=g['gene']['canonical']['id'] if g['gene'].get('canonical') else None
 p=g.get('protein')
 if isinstance(p,dict):add(s,p.get('accession'),p.get('name'))
for s,g in cog['genes'].items():
 add(s); genes[s].setdefault('ensembl',g.get('ensembl'))
# Strict mapping: exact reviewed accession, otherwise only unique primary symbol; preserve all candidates, never silently pick ambiguous.
byid={}; byname={}
with (root/'uniprot.tsv').open() as f:
 for r in csv.reader(f,delimiter='\t'):
  if r[0]=='Entry':continue
  a,s,n,l,m,fn,loc,go=r
  byid[a]={'accession':a,'primary':s,'name':n,'length':int(l),'massDa':int(m),'function':fn,'location':loc,'goCC':go}
  byname.setdefault(s,[]).append(a)
for s,g in genes.items():
 if not g['accessions']:g['accessions']=byname.get(g.get('currentSymbol',s),[])
 g['proteins']=[byid[a] for a in g['accessions'] if a in byid]
# Exact UniProt protein accession dSILAC table; overall cohort comparator is measured only, not whole proteome.
turn=load(root/'turnover.json'); ids={}; n=len(turn)
for r in turn:
 for a in [r['UniProtID']]:
  if a in byid:ids.setdefault(a,[]).append({'rank':r['rank'],'averageDays':r['t12'],'motorDays':r['mneuron'],'corticalDays':r['cneuron'],'gene':r['gene']})
for g in genes.values():
 for p in g['proteins']:
  if p['accession'] in ids:p['turnover']=ids[p['accession']]
# rMATS ENCODE: use raw (not normalized duplicate) junction-count-only files. Count all tested rows;
# retain exact Ensembl stable ID joins and report source-native Delta PSI as group1 minus group2.
# Never infer neuronal specificity or direct SRSF1 binding. Both cells are transformed.
sources={'K562':'ENCFF707RAF','HepG2':'ENCFF651GFP'}
geneids={g['ensembl'] for g in genes.values() if g.get('ensembl')}
effects={}; backgrounds={}
for cell,ac in sources.items():
 counts={}; sig={}; tested_by_gene={}
 with tarfile.open(root/(ac+'.tar.gz')) as t:
  for m in t.getmembers():
   if not m.isfile() or 'JunctionCountOnly' not in m.name:continue
   typ=Path(m.name).name.split('.')[0]; counts[typ]=[0,0]
   tab=csv.DictReader(io.TextIOWrapper(t.extractfile(m)),delimiter='\t')
   for r in tab:
    id=r['GeneID'].split('.')[0]
    try:fdr=float(r['FDR']);delta=float(r['IncLevelDifference'])
    except ValueError:continue
    if not math.isfinite(fdr) or not math.isfinite(delta):continue
    counts[typ][0]+=1; tested_by_gene.setdefault(id,[0,0])[0]+=1
    if fdr<=.05 and abs(delta)>=.1:
     counts[typ][1]+=1; tested_by_gene[id][1]+=1
     if id in geneids:
      coord={k:v for k,v in r.items() if k not in ('ID','GeneID','geneSymbol','chr','strand','IJC_SAMPLE_1','SJC_SAMPLE_1','IJC_SAMPLE_2','SJC_SAMPLE_2','IncFormLen','SkipFormLen','PValue','FDR','IncLevel1','IncLevel2','IncLevelDifference')}
      sig.setdefault(id,[]).append({'event':typ,'chr':r['chr'],'strand':r['strand'],'deltaPSI':delta,'fdr':fdr,'group1':r['IncLevel1'],'group2':r['IncLevel2'],'coords':coord})
 for id,gcnt in tested_by_gene.items():
  if id in geneids:effects.setdefault(id,{})[cell]={'tested':gcnt[0],'significant':gcnt[1],'events':sorted(sig.get(id,[]),key=lambda r:abs(r['deltaPSI']),reverse=True)}
 backgrounds[cell]={'events':counts,'testedGenes':len(tested_by_gene),'significantGenes':sum(r[1]>0 for r in tested_by_gene.values())}
for g in genes.values():
 if g.get('ensembl') in effects:g['srsf1']=effects[g['ensembl']]
met={'schema':'1','sources':{'uniprot':{'url':'https://rest.uniprot.org/uniprotkb/stream?query=%28organism_id%3A9606%29%20AND%20%28reviewed%3Atrue%29&format=tsv&fields=accession,gene_primary,protein_name,length,mass,cc_function,cc_subcellular_location,go_c','sha256':sha('uniprot.tsv')},'turnover':{'url':'https://neuronprofile.com/assets/data/ProteinT12Browsing.json','paper':'https://pmc.ncbi.nlm.nih.gov/articles/PMC13864226/','sha256':sha('turnover.json'),'n':n,'medianDays':statistics.median(x['t12'] for x in turn),'p90Days':sorted(x['t12'] for x in turn)[math.ceil(n*.9)-1]},'srsf1':{cell:{'url':'https://www.encodeproject.org/files/'+ac+'/','sha256':sha(ac+'.tar.gz'),'assembly':'hg19','method':'rMATS 3.21b junction count only','background':backgrounds[cell]} for cell,ac in sources.items()}}}
# A composition-only proxy: fraction of Cys+Met (sulfur chemistry) and Trp (separate aromatic target).
# All reviewed human sequences are the reference, percentiles by empirical fraction.
from bisect import bisect_right
seqs={}
with (root/'seq.tsv').open() as f:
 for a,seq in csv.reader(f,delimiter='\t'):
  if a=='Entry' or not seq:continue
  seqs[a]=[len(seq),seq.count('C'),seq.count('M'),seq.count('W')]
dist=sorted((c+m)/l for l,c,m,w in seqs.values())
distw=sorted(w/l for l,c,m,w in seqs.values())
for g in genes.values():
 for p in g['proteins']:
  l,c,m,w=seqs.get(p['accession'],[0,0,0,0])
  if l==p['length']:
   p['oxidationComposition']={'cys':c,'met':m,'trp':w,'sulfurFraction':(c+m)/l,'sulfurPercentile':bisect_right(dist,(c+m)/l)*100/len(dist),'trpPercentile':bisect_right(distw,w/l)*100/len(distw)}
met['sources']['sequence']={'url':'https://rest.uniprot.org/uniprotkb/stream?query=%28organism_id%3A9606%29%20AND%20%28reviewed%3Atrue%29&format=tsv&fields=accession,sequence','sha256':sha('seq.tsv'),'n':len(seqs)}
# Reference compartment prevalence: same regex bins on GO CC and reviewed location comments,
# unique UniProt accessions, not inferred tissue occupancy or annotation-based probabilities.
local_patterns={'nucleus':r'nuclear|nucleus|nucleolus|chromosom|chromatin','soma':r'cytoplasm|cytosol|cytoplasmic|cytoskeleton','mito':r'mitochondri','er':r'endoplasmic reticulum|golgi','membrane':r'plasma membrane|cell membrane|cell surface|basolateral|apical membrane','dendrite':r'dendrit|postsynap|spine','axon':r'axon|presynap|synaptic vesicle|bouton','endo':r'endosom|lysosom|phagosome|autophago','outside':r'extracellular|secreted|external side'}
atlas_accessions={p['accession'] for g in genes.values() for p in g['proteins']}
def compartment_stats(ps):
 ps=list(ps); annotated=[p for p in ps if p['location'] or p['goCC']]
 return {'n':len(ps),'annotated':len(annotated),'counts':{key:sum(bool(re.search(rx,re.sub(r'\{[^{}]*\}','',p['location'])+'; '+p['goCC'],re.I)) for p in annotated) for key,rx in local_patterns.items()}}
met['locationBackground']={'reviewedHuman':compartment_stats(byid.values()),'atlas':compartment_stats(byid[a] for a in atlas_accessions)}
out={'meta':met,'genes':genes}
json.dump(out,open('protein-workbench-data.json','w'),ensure_ascii=False,separators=(',',':'))
print('genes',len(genes),'protein',sum(bool(x['proteins']) for x in genes.values()),'turnover',sum(any('turnover' in p for p in x['proteins']) for x in genes.values()),'SRSF1 tested',sum('srsf1' in x for x in genes.values()),'SRSF1 positive',sum(any(z['significant'] for z in x.get('srsf1',{}).values()) for x in genes.values()))
print(met['sources']['turnover']);print(backgrounds)
