"""Rebuild public derived summaries; run with --source-dir containing obtained files.
See README for official URLs and retrieval commands; no raw donor IDs or genomes published."""
import argparse,csv,io,json,re,hashlib,zipfile,collections,statistics,math,glob
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--source-dir',required=True);p.add_argument('--output-dir',default='.');a=p.parse_args()
D=Path(a.source_dir);out=Path(a.output_dir);atlas=json.loads((out/'data.json').read_text());genes={x['symbol']:x for x in atlas['genes']};studySymbols=set(genes);context=json.loads((D/'context_genes.json').read_text());assert not studySymbols&{x['symbol'] for x in context};genes.update({x['symbol']:x for x in context})
accessions={x['protein']['accession']:x['symbol'] for x in genes.values() if x.get('protein')}
UP={}
for f in sorted(list(D.glob('function-*.json'))+list(D.glob('context-*.json'))):
 for row in json.loads(f.read_text())['results']:UP[row['primaryAccession']]=row
assert set(UP)==set(accessions)
# Ontology paths: only is_a and part_of, never propagation through regulates.
obo=(D/'go-basic.obo').read_text();term={};alt={}
for block in obo.split('[Term]')[1:]:
 s=block.split('\n[',1)[0];q=re.search(r'^id: (GO:\d+)$',s,re.M);name=re.search(r'^name: (.+)$',s,re.M)
 if not q or not name or re.search(r'^is_obsolete: true$',s,re.M):continue
 k=q.group(1);term[k]={'name':name.group(1),'parents':re.findall(r'^is_a: (GO:\d+)',s,re.M)+re.findall(r'^relationship: part_of (GO:\d+)',s,re.M)}
 for m in re.findall(r'^alt_id: (GO:\d+)',s,re.M):alt[m]=k
def ancestors(k):
 k=alt.get(k,k);seen=set();todo=[k]
 while todo:
  x=todo.pop()
  if x in seen:continue
  seen.add(x);todo.extend(term.get(x,{}).get('parents',[]))
 return seen
# Independently labeled modules with exact roots, anchored to process/function, not inference of a gene effect.
spec=[
 ('glutamate','Glutamate signaling',['GO:0007215','GO:0008066','GO:0035249'],['R-HSA-420499','R-HSA-210500','R-HSA-442755','R-HSA-399721'],'Excitatory neurotransmission: receptors, presynaptic release and receptor-associated events. Membership is not proof a protein binds glutamate.'),
 ('gaba','GABA signaling',['GO:0007214','GO:0016917','GO:0051932'],['R-HSA-977443','R-HSA-888590'],'Inhibitory and modulatory signaling; ion gradients and cell age change physiological effects.'),
 ('synaptic','Synaptic transmission & plasticity',['GO:0099536','GO:0007268','GO:0048167','GO:0007611'],['R-HSA-112315','R-HSA-112314','R-HSA-6794362'],'Signal transfer and plasticity; not a quantitative cognitive pathway score.'),
 ('release','Synaptic vesicle release & recycling',['GO:0007269','GO:0036465','GO:0006836'],['R-HSA-112310','R-HSA-112308'],'Presynaptic calcium entry, neurotransmitter export, docking, recycling.'),
 ('scaffold','Synapse assembly & scaffold',['GO:0050808','GO:0099084'],['R-HSA-6794362','R-HSA-8849932'],'Organization of synaptic specializations, adhesion and molecular scaffolds.'),
 ('axon','Axon guidance & projection development',['GO:0007411','GO:0007409','GO:0031175','GO:0048812'],['R-HSA-422475','R-HSA-373755','R-HSA-428542'],'Growth cone guidance, pathfinding and extension.'),
 ('dendrite','Dendrites & neuronal differentiation',['GO:0016358','GO:0048666','GO:0030182'],['R-HSA-8985801'],'Neuronal differentiation and dendritic development processes.'),
 ('cytoskeleton','Actin, microtubules & cell architecture',['GO:0007010','GO:0030036','GO:0000226'],[],'Cytoskeletal structure and remodeling; distinct from direct synaptic transmission.'),
 ('adhesion','Cell adhesion & extracellular matrix',['GO:0007155','GO:0098609','GO:0030198'],['R-HSA-9759476'],'Cell-cell and extracellular matrix interactions.'),
 ('ion','Ion channels, gradients & excitability',['GO:0006811','GO:0005216','GO:0001508','GO:0042391','GO:0015075'],['R-HSA-1296071','R-HSA-112308','R-HSA-425561'],'Channel conductance and transport; calcium, potassium, sodium, chloride and membrane potential.'),
 ('transport','Vesicle & protein trafficking',['GO:0016192','GO:0015031'],['R-HSA-5653656'],'Intracellular membrane traffic and protein delivery; not all transport is synaptic.'),
 ('chromatin','Chromatin & transcriptional regulation',['GO:0006325','GO:0006355'],['R-HSA-4839726','R-HSA-74160'],'Transcription factors, chromatin organization and gene regulation.'),
 ('rna','RNA processing & translation',['GO:0006396','GO:0006412'],[],'Transcript processing, turnover and protein synthesis.'),
 ('protein','Protein quality control & autophagy',['GO:0006457','GO:0016567','GO:0006914','GO:0006511'],[],'Protein folding, ubiquitination and degradation.'),
 ('energy','Energy & metabolic production',['GO:0006091'],[],'Metabolic generation of precursors and energy; not specific to neurons.'),
 ('development','Developmental signaling',['GO:0032502'],['R-HSA-1266738'],'Broad developmental process context; may include non-neural tissues.'),
]
assert all(k in term for _,_,ids,_,_ in spec for k in ids)
react=collections.defaultdict(dict);pathways={}
for row in csv.reader(open(D/'reactome_subset.tsv'),delimiter='\t'):
 accession,k,url,name,ev,species=row
 assert species=='Homo sapiens' and accession in accessions
 g=accessions[accession];react[g].setdefault(k,[]);react[g][k]=sorted(set(react[g][k]+[ev]));pathways.setdefault(k,{'name':name,'url':url,'members':{}})['members'][g]=react[g][k]
# Exact source relationship hierarchy, only descendants having mapped participants.
children=collections.defaultdict(set)
if (D/'reactome_relations.tsv').exists():
 for ln in (D/'reactome_relations.tsv').read_text().splitlines():
  s=ln.split('\t')
  if len(s)==2:children[s[0]].add(s[1])
def descendants(roots):
 seen=set();todo=list(roots)
 while todo:
  x=todo.pop()
  if x in seen:continue
  seen.add(x);todo.extend(children[x])
 return seen
groups=[dict(id=i,name=n,goRoots=[{'id':k,'name':term[k]['name']} for k in gr],reactomeRoots=rr,description=h,members={}) for i,n,gr,rr,h in spec]
uprows={};knownids={};experimental={'EXP','IDA','IPI','IMP','IGI','IEP','HTP','HDA','HMP','HGI','HEP'}
for acc,x in UP.items():
 g=accessions[acc];refs=x.get('uniProtKBCrossReferences',[]);go=[];ens=set();ent=set()
 for v in refs:
  q={p['key']:p['value'] for p in v.get('properties',[])}
  if v['database']=='Ensembl' and q.get('GeneId'):ens.add(q['GeneId'].split('.')[0])
  if v['database']=='GeneID':ent.add(v['id'])
  if v['database']!='GO' or not q.get('GoTerm','').startswith(('P:','F:')):continue
  raw=v['id'];k=alt.get(raw,raw);code=q.get('GoEvidenceType','');go.append({'id':raw,'term':q['GoTerm'][2:],'aspect':q['GoTerm'][0],'code':code,'experimental':code.split(':')[0] in experimental,'pubmed':[z['id'] for z in v.get('evidences',[]) if z.get('source')=='PubMed' and z.get('id','').isdigit()]})
 for m in groups:
  roots={r['id'] for r in m['goRoots']};hits=[v['id'] for v in go if roots&ancestors(v['id'])]
  rp=sorted(set(react[g])&descendants(m['reactomeRoots']))
  if hits or rp:m['members'][g]={'go':hits,'reactome':rp}
 knownids[g]={'ensembl':sorted(ens),'entrez':sorted(ent)}
 uprows[g]={'accession':acc,'go':go,'pathways':react[g]}
for k in genes:
 if k not in uprows:uprows[k]={'accession':None,'go':[],'pathways':{}}
paths={'schema':'brain-pathway-v1','sourceDate':'2026-12-28','goRelease':re.search(r'^data-version: (.+)$',obo,re.M).group(1),'reactomeRelease':(D/'reactome_version.txt').read_text().strip() if (D/'reactome_version.txt').exists() else 'not recorded','reactomeMappingSha256':hashlib.sha256((D/'reactome_subset.tsv').read_bytes()).hexdigest(),'groups':groups,'genes':uprows,'pathways':pathways,'studySymbols':sorted(studySymbols),'contextGenes':context}
(out/'pathway-data.json').write_text(json.dumps(paths,separators=(',',':'),ensure_ascii=False))
# BrainSpan: verify exact stable-gene matching. Do not publish source donor IDs or sample-level data.
z=zipfile.ZipFile(D/'brainspan-gencode10.zip');rows=list(csv.DictReader(io.TextIOWrapper(z.open('rows_metadata.csv'))));columns=list(csv.DictReader(io.TextIOWrapper(z.open('columns_metadata.csv'))))
byens=collections.defaultdict(list);byent=collections.defaultdict(list);bysym=collections.defaultdict(list)
for r in rows:
 byens[r['ensembl_gene_id']].append(r);byent[r['entrez_id']].append(r);bysym[r['gene_symbol']].append(r)
match={};holds={}
for g,rec in genes.items():
 ids=knownids.get(g,{'ensembl':[],'entrez':[]});ens={r['row_num']:r for k in ids['ensembl'] for r in byens[k]};ent={r['row_num']:r for k in ids['entrez'] for r in byent[k]};sy={r['row_num']:r for s in [g,rec['currentSymbol']] for r in bysym[s]}
 if len(ens)==1:
  r=next(iter(ens.values()));method='Exact Ensembl stable gene ID'
 elif len(ens)>1:holds[g]='Multiple exact Ensembl rows; held';continue
 elif len(ent)==1:
  r=next(iter(ent.values()));method='Exact Entrez Gene ID'
 elif len(ent)>1:holds[g]='Multiple Entrez rows; held';continue
 elif len(sy)==1:
  # Do not accept a symbol if a known stable ID disagrees; historical Ensembl may have changed.
  r=next(iter(sy.values()))
  if ids['ensembl'] and r['ensembl_gene_id'] not in ids['ensembl']:holds[g]='Symbol match with different Ensembl ID; held';continue
  method='Unique historical/current exact symbol (no conflicting Ensembl ID)'
 else:holds[g]='No unique matched source row';continue
 match[g]={'record':r,'method':method}
assert [int(x['column_num']) for x in columns]==list(range(1,len(columns)+1))
reverse={m['record']['row_num']:g for g,m in match.items()};assert len(reverse)==len(match)
def getage(age):
 n,u=age.split();n=float(n)
 if u=='pcw':return n,('p1' if n<=9 else 'p2' if n<=13 else 'p3' if n<=19 else 'p4' if n<=26 else 'p5')
 if u=='mos':return n/12,'infant'
 if u=='yrs':return n,('early' if n<5 else 'child' if n<13 else 'teen' if n<20 else 'adult')
 raise ValueError(age)
stages=[('p1','8–9 pcw','Prenatal'),('p2','12–13 pcw','Prenatal'),('p3','16–19 pcw','Prenatal'),('p4','21–26 pcw','Prenatal'),('p5','35–37 pcw','Prenatal'),('infant','4–10 months','Postnatal'),('early','1–4 years','Postnatal'),('child','8–11 years','Postnatal'),('teen','13–19 years','Postnatal'),('adult','21–40 years','Postnatal')]
regions={x['structure_acronym']:x['structure_name'] for x in columns}
cortex={'STC','DFC','VFC','ITC','V1C','IPC','MFC','OFC','A1C','M1C','S1C','M1C-S1C','Ocx','PCx','TCx'}
regionkeys=['CORTEX']+sorted(regions)
regions['CORTEX']='Pooled sampled neocortex (donor-balanced, variable region composition)'
bins=collections.defaultdict(lambda:collections.defaultdict(list))
for i,x in enumerate(columns):
 st=getage(x['age'])[1];reg=x['structure_acronym'];don=x['donor_id']
 bins[(reg,st)][don].append(i)
 if reg in cortex:bins[('CORTEX',st)][don].append(i)
def q(a,p):
 x=sorted(a);v=(len(x)-1)*p;l=int(v);return x[l]+(x[min(l+1,len(x)-1)]-x[l])*(v-l)
data={};scanned=0;nonfinite=0
for raw in io.TextIOWrapper(z.open('expression_matrix.csv')):
 rid=raw.split(',',1)[0]
 if rid not in reverse:continue
 gene=reverse[rid];line=next(csv.reader([raw]));assert len(line)==len(columns)+1
 vals=[]
 for v in line[1:]:
  try:f=float(v);assert math.isfinite(f) and f>=0;vals.append(f)
  except:vals.append(None);nonfinite+=1
 result={}
 for reg in regionkeys:
  series=[]
  for st,_,_ in stages:
   sets=bins.get((reg,st),{});donors=[];n=0
   for idx in sets.values():
    vs=[vals[i] for i in idx if vals[i] is not None]
    if vs:donors.append(statistics.median(vs));n+=len(vs)
   # donor medians; IQR suppressed when n<2. Values rounded to 5 significant digits.
   rnd=lambda v:float(f'{v:.5g}')
   series.append([rnd(statistics.median(donors)),rnd(q(donors,.25)) if len(donors)>1 else None,rnd(q(donors,.75)) if len(donors)>1 else None,len(donors),n] if donors else None)
  result[reg]=series
 m=match[gene]
 data[gene]={'row':int(rid),'sourceSymbol':m['record']['gene_symbol'],'ensembl':m['record']['ensembl_gene_id'],'entrez':m['record']['entrez_id'],'method':m['method'],'regions':result}
 scanned+=1
assert scanned==len(match)
counts=[{'region':reg,'byStage':[{'donors':len(bins.get((reg,st),{})),'samples':sum(map(len,bins.get((reg,st),{}).values()))} for st,_,_ in stages]} for reg in regionkeys]
source={'schema':'brain-development-v1','sourceDate':'2026-12-28','sourceUrl':'https://brainspan.org/api/v2/well_known_file_download/267666525','sha256':hashlib.sha256((D/'brainspan-gencode10.zip').read_bytes()).hexdigest(),'nSourceRows':len(rows),'nSamples':len(columns),'nDonors':len({x['donor_id'] for x in columns}),'nRegions':len(regions)-1,'nMatched':len(data),'nStudyMatched':len(studySymbols&set(data)),'nContextMatched':len(set(data)-studySymbols),'nNonfinite':nonfinite,'stages':[{'id':i,'label':n,'period':p} for i,n,p in stages],'regions':[{'id':k,'name':regions[k]} for k in regionkeys],'coverage':counts,'genes':data,'holds':holds}
(out/'development-data.json').write_text(json.dumps(source,separators=(',',':'),ensure_ascii=False))
print('Reactome mappings',sum(len(v['members']) for v in pathways.values()),'distinct paths',len(pathways),'genes with Reactome',len([g for g in uprows if uprows[g]['pathways']]))
print('GO P/F annotations',sum(len(x['go']) for x in uprows.values()),'modules',[(m['id'],len(m['members'])) for m in groups])
print('BrainSpan matched',len(data),'holds',holds,'nonfinite source values',nonfinite,'samples',len(columns),'donors',source['nDonors'])
for g in ['ADGRB2','ADTRP','NYAP2','GRM3','GRM8','SHANK3','ROBO2','ADCY8','DCC','SEMA6D']:
 if g in data:print(g,data[g]['sourceSymbol'],data[g]['method'],[q[0] if q else None for q in data[g]['regions']['CORTEX']])
