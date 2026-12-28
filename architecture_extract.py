#!/usr/bin/env python3
"""Generate public, compact, reference-only protein/gene architecture evidence."""
import argparse, bisect, collections, csv, gzip, hashlib, json, math, re, statistics
from pathlib import Path
P=argparse.ArgumentParser();P.add_argument('--reference-dir',required=True);P.add_argument('--out',default='architecture-data.json');args=P.parse_args();D=Path(args.reference_dir)
base=json.load(open('data.json'))['genes']; context=json.load(open('pathway-data.json'))['contextGenes']; extra=json.load(open(D/'extra_genes.json')) if (D/'extra_genes.json').exists() else []
original={g['symbol'] for g in base}; targets={g['symbol']:g for g in base+context+extra}; aliases=collections.defaultdict(list)
profile_path=Path('cognition-profile-data.json')
profile=json.loads(profile_path.read_text()).get('genes',{}) if profile_path.exists() else {}
stable_alias=collections.defaultdict(list)
for k,g in targets.items():
 stable=profile.get(k,{}).get('ensembl','').split('.')[0]
 if stable.startswith('ENSG'):stable_alias[stable].append(k)
 for sym in {k,g.get('currentSymbol',k)}:aliases[sym].append(k)
# Only primary chromosomes, no assembly patch duplicates; coordinates 1-based closed.
CHROMS={f'chr{i}' for i in range(1,23)}|{'chrX','chrY','chrM'}
attrs_re=re.compile(r'([\w_]+) "([^"]+)"')
def attributes(s):
 d={};tags=[]
 for k,v in attrs_re.findall(s):
  if k=='tag':tags.append(v)
  else:d[k]=v
 d['tags']=tags;return d
def junctions(exons,strand):
 ex=sorted(set(exons))
 if strand=='+':return {(a[1],b[0]) for a,b in zip(ex,ex[1:]) if a[1]+1<b[0]}
 return {(b[0],a[1]) for a,b in zip(ex,ex[1:]) if a[1]+1<b[0]}
def summarize(g,details=False):
 tx=[t for t in g['transcripts'].values() if t['exons']]
 if not tx:return None
 for t in tx:
  t['exons']=sorted(set(t['exons']));t['junctions']=junctions(t['exons'],g['strand']);t['splicedLength']=sum(y-x+1 for x,y in t['exons'])
 def rank(t):
  tags=t['tags'];return (0 if 'MANE_Select' in tags else 1 if 'Ensembl_canonical' in tags else 2 if any(s.startswith('appris_principal') for s in tags) else 3 if t['type']=='protein_coding' else 4,-t['cdsLength'],-t['splicedLength'],t['id'])
 can=min(tx,key=rank);why=['MANE Select','Ensembl canonical','APPRIS principal fallback','Longest annotated coding CDS fallback','Longest annotated spliced transcript fallback'][rank(can)[0]]
 js=set().union(*(t['junctions'] for t in tx));ex=set().union(*(set(t['exons']) for t in tx));do={a for a,b in js};ac={b for a,b in js};cdo={a for a,b in can['junctions']};cac={b for a,b in can['junctions']}
 byD=collections.defaultdict(set);byA=collections.defaultdict(set)
 for a,b in js:byD[a].add(b);byA[b].add(a)
 m={'transcripts':len(tx),'codingTranscripts':sum(t['type']=='protein_coding' for t in tx),'canonicalExons':len(can['exons']),'uniqueExons':len(ex),'junctions':len(js),'donors':len(do),'acceptors':len(ac),'extraDonors':len(do-cdo),'extraAcceptors':len(ac-cac),'extraJunctions':len(js-can['junctions']),'altDonorPartnerGroups':sum(len(v)>1 for v in byA.values()),'altAcceptorPartnerGroups':sum(len(v)>1 for v in byD.values()),'spanBp':g['end']-g['start']+1}
 if details:
  # actual data below
  canrec={'id':can['id'],'reason':why,'exons':can['exons'],'tags':can['tags'],'type':can['type'],'splicedLength':can['splicedLength'],'cdsLength':can['cdsLength']}
  # Complete transcript counts; individual transcript exon rows are compact, sorted by canonical status.
  txs=sorted(tx,key=rank)
  return {'symbol':g['symbol'],'id':g['id'],'chr':g['chr'],'start':g['start'],'end':g['end'],'strand':g['strand'],'geneType':g['type'],'metrics':m,'canonical':canrec,'transcripts':[{'id':t['id'],'type':t['type'],'exons':t['exons'],'tags':[a for a in t['tags'] if a=='MANE_Select' or a=='Ensembl_canonical' or a.startswith('appris_principal')],'canonical':t['id']==can['id']} for t in txs],'spliceJunctions':sorted(js),'allExons':sorted(ex)}
 return m
selected=collections.defaultdict(list);background=collections.defaultdict(list);gene=None;seen=0
def flush(g):
 global seen
 if not g:return
 names=set(aliases.get(g['symbol'],[]))|set(stable_alias.get(g['id'].split('.')[0],[]))
 if g['type']=='protein_coding':
  m=summarize(g)
  if m:
   for k,v in m.items():background[k].append(v)
   seen+=1
 if names:
  detail=summarize(g,True)
  if detail:
   for k in names:selected[k].append(detail)
with gzip.open(D/'gencode49.gtf.gz','rt') as f:
 for line in f:
  if line.startswith('#'):continue
  row=line.rstrip('\n').split('\t')
  if len(row)!=9:continue
  chrom,_,feature,st,en,_,strand,_,att=row
  if feature=='gene':
   flush(gene);gene=None
   if chrom not in CHROMS:continue
   a=attributes(att)
   if a.get('gene_type')!='protein_coding' and not aliases.get(a.get('gene_name')) and not stable_alias.get(a['gene_id'].split('.')[0]):continue
   gene={'id':a['gene_id'],'symbol':a.get('gene_name'),'type':a.get('gene_type'),'chr':chrom,'start':int(st),'end':int(en),'strand':strand,'transcripts':{}}
  elif gene is not None and feature in ('transcript','exon','CDS'):
   a=attributes(att);gid=a.get('gene_id');tid=a.get('transcript_id')
   if gid!=gene['id'] or not tid:continue
   t=gene['transcripts'].setdefault(tid,{'id':tid,'type':a.get('transcript_type','unknown'),'tags':[],'exons':[],'cdsLength':0})
   if feature=='transcript':t['tags']=a['tags']
   elif feature=='exon':t['exons'].append((int(st),int(en)))
   elif feature=='CDS':t['cdsLength']+=int(en)-int(st)+1
flush(gene)
assert seen>18000,(seen,len(selected))
for v in background.values():v.sort()
def pct(v,x):return round(100*(bisect.bisect_left(v,x)+bisect.bisect_right(v,x))/(2*len(v)),2) if v else None
def q(v,p):return v[round((len(v)-1)*p)]
bg={k:{'n':len(v),'median':statistics.median(v),'q10':q(v,.1),'q25':q(v,.25),'q75':q(v,.75),'q90':q(v,.9),'q95':q(v,.95),'q99':q(v,.99),'max':v[-1]} for k,v in background.items()}
# UniProt reviewed human protein snapshot, canonical sequences.
KD={'I':4.5,'V':4.2,'L':3.8,'F':2.8,'C':2.5,'M':1.9,'A':1.8,'G':-.4,'T':-.7,'S':-.8,'W':-.9,'Y':-1.3,'P':-1.6,'H':-3.2,'E':-3.5,'Q':-3.5,'D':-3.5,'N':-3.5,'K':-3.9,'R':-4.5}
def calc_pi(c):
 def charge(ph):
  return sum(n/(1+10**(ph-p)) for n,p in [(1,9.69),(c['K'],10.53),(c['R'],12.48),(c['H'],6.00)])-sum(n/(1+10**(p-ph)) for n,p in [(1,2.34),(c['D'],3.86),(c['E'],4.25),(c['C'],8.33),(c['Y'],10.07)])
 lo,hi=0,14
 for _ in range(45):
  mid=(lo+hi)/2
  if charge(mid)>0:lo=mid
  else:hi=mid
 return round((lo+hi)/2,2)
protein=json.load(open(D/'proteins.json'))
prot_background=collections.defaultdict(list)
if (D/'uniprot-human-reviewed.tsv').exists():
 for r in csv.reader(open(D/'uniprot-human-reviewed.tsv'),delimiter='\t'):
  try:prot_background['aaLength'].append(int(r[1]));prot_background['massDa'].append(int(r[2].replace(',','')))
  except (ValueError,IndexError):pass
 for v in prot_background.values():v.sort()
for k,v in prot_background.items():
 if v:bg[k]={'n':len(v),'median':statistics.median(v),'q10':q(v,.1),'q25':q(v,.25),'q75':q(v,.75),'q90':q(v,.9),'q95':q(v,.95),'q99':q(v,.99),'max':v[-1]}
# Primary-source regulator snapshots. CollecTRI default activation is expressly weak/provisional, not verified activating evidence.
tf=collections.defaultdict(dict)
for r in csv.reader(open(D/'trrust.tsv'),delimiter='\t'):
 if len(r)<4:continue
 src,tgt,mode,refs=r[:4];rec=tf[tgt].setdefault(src,{'tf':src,'trrust':[],'collectri':[]})
 rec['trrust'].append({'mode':mode,'pmids':sorted(set(re.findall(r'\d+',refs)))})
for r in csv.DictReader(open(D/'collectri-regulons.csv')):
 tgt=r['target'];src=r['source'];rec=tf[tgt].setdefault(src,{'tf':src,'trrust':[],'collectri':[]})
 rec['collectri'].append({'weight':int(float(r['weight'])),'decision':r['sign_decision'],'pmids':sorted(set(re.findall(r'(?<=:)\d+',r.get('references','')))),'resources':r['resources'].split(';')})
def tfs(g):
 agg={}
 for name in {g['symbol'],g.get('currentSymbol',g['symbol'])}:
  for src,x in tf[name].items():
   rec=agg.setdefault(src,{'tf':src,'trrust':[],'collectri':[]})
   for k in ('trrust','collectri'):
    for row in x[k]:
     if row not in rec[k]:rec[k].append(row)
 for rec in agg.values():
  act={p for x in rec['trrust'] if x['mode']=='Activation' for p in x['pmids']}|{p for x in rec['collectri'] if x['weight']==1 and x['decision']=='PMID' for p in x['pmids']}
  rep={p for x in rec['trrust'] if x['mode']=='Repression' for p in x['pmids']}|{p for x in rec['collectri'] if x['weight']==-1 and x['decision']=='PMID' for p in x['pmids']}
  rec['activationRefs']=sorted(act);rec['repressionRefs']=sorted(rep)
  rec['status']='conflicting signed evidence' if act and rep else 'activation evidence' if act else 'repression evidence' if rep else 'indirect / unknown sign'
 return sorted(agg.values(),key=lambda r:(-len(r['activationRefs']),-len(r['repressionRefs']),r['tf']))
tracks={t:json.load(open(D/(t+'.json')))[t] for t in ('har2649','hars312')}
assert len(tracks['har2649'])==2647 and len(tracks['hars312'])==312
def classify_hars(a):
 res={}
 for tr,xs in tracks.items():
  hits=[];nearest=None;ts=a['canonical']['exons'];tss=ts[0][0] if a['strand']=='+' else ts[-1][1]
  # 2 kb immediately upstream, excludes the first transcribed base.
  pro=(max(1,tss-2000),tss-1) if a['strand']=='+' else (tss+1,tss+2000)
  for x in xs:
   if x['chrom']!=a['chr']:continue
   lo=x['chromStart']+1;hi=x['chromEnd'];dist=max(0,a['start']-hi-1,lo-a['end']-1)
   hit={'name':x['name'],'start':lo,'end':hi,'distanceBp':dist}
   if nearest is None or dist<nearest['distanceBp']:nearest=hit.copy()
   if dist>100000:continue
   labels=[]
   if hi>=a['start'] and lo<=a['end']:
    labels.append('gene-span overlap')
    if any(hi>=s and lo<=e for s,e in a['allExons']):labels.append('annotated exon overlap')
    else:labels.append('no annotated exon overlap')
   if hi>=pro[0] and lo<=pro[1]:labels.append('2 kb upstream of reference-transcript TSS')
   if not labels:labels.append('nearby flank only')
   hits.append(dict(hit,context=labels))
  res[tr]={'within100kb':sorted(hits,key=lambda z:(z['distanceBp'],z['start'])),'nearest':nearest,'overlapCount':sum('gene-span overlap' in h['context'] for h in hits),'promoterCount':sum(any('upstream' in c for c in h['context']) for h in hits)}
 return res
# Explicit stable-ID selection when available, aliases validated from original atlas.
out=[]
for k,g in sorted(targets.items()):
 a=g.get('protein') or {};acc=a.get('accession');p=protein.get(acc);gene_matches=selected.get(k,[])
 chosen=None;mapping='unmapped'
 if len(gene_matches)==1:chosen=gene_matches[0];mapping='exact source/current gene symbol or verified historical stable gene ID on primary chromosome'
 elif len(gene_matches)>1:
  en={profile.get(k,{}).get('ensembl','').split('.')[0]}
  for ref in (p or {}).get('uniProtKBCrossReferences',[]):
   if ref.get('database')=='Ensembl':
    for prop in ref.get('properties',[]):
     if prop['key']=='GeneId':en.add(prop['value'].split('.')[0])
  mm=[a for a in gene_matches if a['id'].split('.')[0] in en]
  if len(mm)==1:chosen=mm[0];mapping='resolved by exact UniProt-Ensembl gene ID'
  else:mapping='ambiguous gene symbol; held'
 pr=None
 if p:
  seq=p['sequence']['value'];n=p['sequence']['length'];assert n==len(seq)
  count=collections.Counter(seq);valid=sum(count[a] for a in KD)
  ft=p.get('features',[])
  fs=[{'type':f['type'],'start':f.get('location',{}).get('start',{}).get('value'),'end':f.get('location',{}).get('end',{}).get('value'),'description':f.get('description','')} for f in ft]
  pr={'accession':acc,'aaLength':n,'massDa':p['sequence']['molWeight'],'gravy':round(sum(count[a]*v for a,v in KD.items())/valid,3) if valid==n else None,'theoreticalPI':calc_pi(count) if valid==n else None,'chargedFraction':round(sum(count[a] for a in 'DEKRH')/n,4),'aromaticFraction':round(sum(count[a] for a in 'FWY')/n,4),'domainCount':sum(f['type']=='Domain' for f in fs),'transmembraneCount':sum(f['type']=='Transmembrane' for f in fs),'signalPeptideCount':sum(f['type']=='Signal' for f in fs),'features':fs,'percentiles':{q:pct(prot_background[q],v) for q,v in [('aaLength',n),('massDa',p['sequence']['molWeight'])] if prot_background.get(q)}}
 if chosen:
  chosen=dict(chosen);chosen['mapping']=mapping;chosen['percentiles']={q:pct(background[q],v) for q,v in chosen['metrics'].items()} if chosen['geneType']=='protein_coding' else {};chosen['hars']=classify_hars(chosen);chosen.pop('allExons',None)
 morph=g.get('morph2023') or {};harlabels=[{'endpoint':ep,'set':v.get('set','')} for ep,v in morph.items() if isinstance(v,dict) and 'HAR' in v.get('set','')]
 out.append({'symbol':k,'currentSymbol':chosen['symbol'] if chosen else g.get('currentSymbol',k),'context':bool(g.get('context')),'originalStudy':k in original,'eas':bool(g.get('eas')),'global2018':bool(g.get('global2018')),'name':a.get('name',k),'proteinMapping':g.get('proteinMapping','Original reviewed UniProt accession'), 'gene':chosen,'geneMapping':mapping,'protein':pr,'tf':tfs(g),'harStudyMembership':harlabels})
digest=lambda x:hashlib.sha256((D/x).read_bytes()).hexdigest()
meta={'schema':'brain-architecture-v1','sourceDate':'2026-12-28','gencode':{'release':49,'assembly':'GRCh38.p14','url':'https://www.gencodegenes.org/human/release_49.html','data':'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.annotation.gtf.gz','sha256':digest('gencode49.gtf.gz'),'proteinCodingBackground':seen},'uniprot':{'url':'https://www.uniprot.org','reviewedBackground':len(prot_background.get('aaLength',[])),'date':'2026-12-28'},'har':{'legacy':{'items':2647,'url':'https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=unusualcons','api':'https://api.genome.ucsc.edu/getData/track?genome=hg38;track=har2649','reference':'Capra et al. 2013 / Pollard Lab compiled HAR list, UCSC GRCh38 liftover'},'zoo':{'items':312,'url':'https://pmc.ncbi.nlm.nih.gov/articles/PMC10999243/','api':'https://api.genome.ucsc.edu/getData/track?genome=hg38;track=hars312','reference':'Keough et al. Science 2023, Zoonomia'}},'tf':{'trrust':'https://www.grnpedia.org/trrust/downloadnetwork.php','trrustLicense':'CC BY-SA 4.0','collectri':'https://doi.org/10.5281/zenodo.8192729','collectriLicense':'CC BY 4.0','reference':'https://doi.org/10.1093/nar/gkad841'},'background':bg}
Path(args.out).write_text(json.dumps({'meta':meta,'records':out},separators=(',',':'),allow_nan=False))
print('records',len(out),'gene',sum(bool(r['gene']) for r in out),'protein',sum(bool(r['protein']) for r in out),'TF',sum(bool(r['tf']) for r in out),'activation',sum(any(x['activationRefs'] for x in r['tf']) for r in out),'HAR overlap',sum(bool(r['gene'] and any(t['overlapCount'] for t in r['gene']['hars'].values())) for r in out),'coding background',seen)
print('unmapped gene',[(r['symbol'],r['geneMapping']) for r in out if not r['gene']]);print('unmapped protein',[r['symbol'] for r in out if not r['protein']]);print('bytes',Path(args.out).stat().st_size)
