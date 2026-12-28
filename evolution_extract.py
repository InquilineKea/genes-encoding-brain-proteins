"""Reproducible Ensembl Compara v116 protein identity + aligned coding sequence survey.
Pairwise Nei-Gojobori estimates, not model-based branch rates.
No sequences or human subject data are published; sources restricted to reference genes."""
from pathlib import Path
from functools import lru_cache
import json,re,hashlib,math,csv,statistics,sys,urllib.request,urllib.error,concurrent.futures as cf,time,collections,os,itertools,argparse
SP={'chimp':'pan_troglodytes','gorilla':'gorilla_gorilla','macaque':'macaca_mulatta','mouse':'mus_musculus'}
CHRS={str(i) for i in range(1,23)}|{'X','Y'}
# Standard nuclear genetic code.
bases='TCAG'
aa='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
code=dict(zip((''.join(x) for x in itertools.product(bases,repeat=3)),aa))
GOOD={k for k,v in code.items() if v!='*'}
@lru_cache(None)
def synsites(a):
 return sum(code[a[:i]+x+a[i+1:]]==code[a] for i in range(3) for x in 'ACGT' if x!=a[i])/3
@lru_cache(None)
def changes(a,b):
 dif=[i for i in range(3) if a[i]!=b[i]]
 if not dif:return 0.,0.
 paths=[]
 for perm in itertools.permutations(dif):
  cur=a;S=0;ok=True
  for i in perm:
   nxt=cur[:i]+b[i]+cur[i+1:]
   if nxt not in GOOD:ok=False;break
   S+=code[cur]==code[nxt];cur=nxt
  if ok:paths.append(S)
 if not paths:return None
 s=sum(paths)/len(paths);return s,len(dif)-s
def jc(v):
 return -.75*math.log1p(-4*v/3) if 0<=v<.75 else None
def calc(codons,src,target,mincodons=100):
 s=n=ss=0.;used=0;exact=ident=0
 for a,b in codons:
  if a not in GOOD or b not in GOOD:continue
  z=changes(a,b)
  if z is None:continue
  used+=1;exact+=a==b;ident+=code[a]==code[b];s+=z[0];n+=z[1];ss+=(synsites(a)+synsites(b))/2
 ns=3*used-ss
 ds=jc(s/ss) if ss>0 else None
 dn=jc(n/ns) if ns>0 else None
 cs=used/src if src else 0;ct=used/target if target else 0
 if used<mincodons:hold='Fewer than %d comparable codons'%mincodons
 elif min(cs,ct)<.8:hold='Less than 80% coding coverage'
 elif s<3:hold='Fewer than 3 inferred synonymous changes'
 elif ds is None or dn is None:hold='JC correction undefined (saturation)'
 elif ds<.002:hold='dS below 0.002'
 elif ds>1:hold='dS above 1 (conservative saturation hold)'
 else:hold=None
 rnd=lambda x:round(x,6) if x is not None else None
 return dict(alignedCodons=used,humanCodons=src,targetCodons=target,humanCoverage=rnd(cs),targetCoverage=rnd(ct),codonIdentity=rnd(exact/used) if used else None,aaAlignedIdentity=rnd(ident/used) if used else None,synChanges=rnd(s),nonSynChanges=rnd(n),synSites=rnd(ss),nonSynSites=rnd(ns),dN=rnd(dn),dS=rnd(ds),omega=rnd(dn/ds) if hold is None else None,hold=hold)
def align(a,b,windows=False):
 a=a.upper();b=b.upper()
 if len(a)!=len(b) or len(a)%3:return {'hold':'Alignment lengths differ or are not a multiple of 3','omega':None}
 codons=list(zip([a[i:i+3] for i in range(0,len(a),3)],[b[i:i+3] for i in range(0,len(b),3)]))
 # Exclude stop codons, all-gap codons, and ambiguous/partial gap from comparisons.
 src=sum(x!='---' for x,y in codons);tar=sum(y!='---' for x,y in codons)
 result=calc(codons,src,tar)
 result['partialGapCodons']=sum(('-' in x and x!='---') or ('-' in y and y!='---') for x,y in codons)
 result['excludedCodons']=len(codons)-result['alignedCodons']
 if result['partialGapCodons']:
  result['omega']=None;result['hold']='Partial-gap codon alignment; frame uncertain'
 if windows:
  ww=collections.defaultdict(list);p=0
  for x,y in codons:
   if x!='---':p+=1
   if p>0 and x!='---':ww[(p-1)//100].append((x,y))
  result['windows']=[]
  for k,val in sorted(ww.items()):
   r=calc(val,len(val),sum(y!='---' for x,y in val),60)
   result['windows'].append({'start':k*100+1,'end':k*100+len(val),**{k:r[k] for k in ['alignedCodons','humanCoverage','aaAlignedIdentity','synChanges','nonSynChanges','dN','dS','omega','hold']}})
 return result
def read_tsv(path):return [l.rstrip('\n').split('\t') for l in path.open()]
def getJSON(url,tries=2,timeout=22):
 for i in range(tries):
  try:
   with urllib.request.urlopen(urllib.request.Request(url,headers={'Content-Type':'application/json','User-Agent':'brain-protein-evolution-lab/1.0'}),timeout=timeout) as r:return json.load(r)
  except urllib.error.HTTPError as e:
   if e.code in (400,404):return {'error':str(e)}
   if i+1<tries:time.sleep(min(6,float(e.headers.get('Retry-After',2))))
  except Exception as e:
   if i+1<tries:time.sleep(1)
 return {'error':'No valid response after bounded attempts'}
def build(work,out,baselineN=220,extra=None):
 work=Path(work);out=Path(out);out.mkdir(exist_ok=True)
 allgenes={x[0]:(x[1],x[2]) for x in read_tsv(work/'genes.tsv') if len(x)>=4 and x[2] in CHRS}
 symbols=collections.defaultdict(list)
 for k,(name,chrom) in allgenes.items():symbols[name].append(k)
 A=json.load(open(out/'data.json'))['genes'];P=json.load(open(out/'pathway-data.json'))['contextGenes'];D=json.load(open(out/'development-data.json'))['genes']
 roster={};held={}
 for g in [*A,*P]:
  sym=g['symbol'];cur=g['currentSymbol'];ids=symbols[cur];old=D.get(sym,{}).get('ensembl')
  if len(ids)!=1:held[sym]={'currentSymbol':cur,'hold':'Noncoding or no unique primary-chromosome protein-coding gene in current release'};continue
  roster[sym]={'symbol':sym,'currentSymbol':cur,'id':ids[0],'chromosome':allgenes[ids[0]][1],'class':'context' if g.get('context') else 'study','mapping':'Current symbol exact unique primary gene'+(' + BrainSpan stable ID' if old==ids[0] else ' (current release differs from historical row)' if old else '')}
 if extra:
  extras=json.load(open(extra));extras=extras.get('core',[]) if isinstance(extras,dict) else extras
  for g in extras:
   sym=g if isinstance(g,str) else g.get('symbol');cur=sym if isinstance(g,str) else g.get('currentSymbol',sym)
   if sym in roster:roster[sym]['alsoEAS']=True;continue
   # HGNC complete-set 2026-12-28: two historical source symbols map uniquely.
   cur={'C2orf88':'AKAP19','SMIM11A':'SMIM11','MANEA-AS1':'MANEA-DT'}.get(cur,cur)
   if not cur or sym in held:continue
   ids=symbols[cur]
   if len(ids)!=1:held[sym]={'currentSymbol':cur,'hold':'Noncoding or no unique primary-chromosome protein-coding gene in current release'};continue
   roster[sym]={'symbol':sym,'currentSymbol':cur,'id':ids[0],'chromosome':allgenes[ids[0]][1],'class':'eastAsian','mapping':'Current symbol exact unique primary gene'}
 exclude={v['id'] for v in roster.values()}
 # Deterministic sample, independently selected before checking orthology.
 refsorted=sorted((k for k in allgenes if k not in exclude),key=lambda v:hashlib.sha256(('evolution-baseline-v1|'+v).encode()).digest())
 reference=refsorted[:baselineN]
 references=set(reference); landmarks='ACTB GAPDH HPRT1 RPLP0 TBP TUBB PPIA UBC B2M TP53 BRCA1 HBB HBA1 ALB INS MYH7 COX4I1 PCNA POLR2A MLH1 APOE MECP2'.split()
 for sym in landmarks:
  ids=symbols[sym]
  if len(ids)==1 and ids[0] not in exclude and sym not in roster:
   roster[sym]={'symbol':sym,'currentSymbol':sym,'id':ids[0],'chromosome':allgenes[ids[0]][1],'class':'reference','mapping':'Named reference control, not random baseline'}
 # Genome-wide identity summary using one unique high-confidence one-to-one mapping per species, excluding selected study/context genes.
 mart={}
 backgrounds={}
 for sp in SP:
  rows=collections.defaultdict(dict)
  for v in read_tsv(work/(sp+'.tsv')):
   if len(v)!=6 or v[0] not in allgenes or not v[1]:continue
   try:r=dict(id=v[1],type=v[2],targetIdentity=float(v[3]),humanIdentity=float(v[4]),confidence=int(v[5]))
   except ValueError:continue
   rows[v[0]][v[1]]=r
  mart[sp]=rows
  vals=[]
  for id,h in rows.items():
   if id in exclude:continue
   one=[r for r in h.values() if r['type']=='ortholog_one2one' and r['confidence']==1]
   if len(one)==1 and len(h)==1:vals.append(one[0]['humanIdentity'])
  backgrounds[sp]={'n':len(vals),'humanIdentity':sorted(vals)}
 # REST alignments with current Compara. Cache only condensed outputs; stage-specific windows for atlas and named references.
 cache=work/'aligned';cache.mkdir(exist_ok=True)
 ids=sorted(set([v['id'] for v in roster.values()]+reference));atlasids={v['id'] for v in roster.values()};done=0
 # Retrieve all four species in a single request per gene. Limit 6 concurrent connections.
 def retrieve(id):
  path=cache/(id+'.json')
  if path.exists():
   old=json.loads(path.read_text())
   need=id in atlasids and any(h.get('estimate') and 'windows' not in h['estimate'] and h['estimate'].get('alignedCodons') is not None for hs in old.get('species',{}).values() for h in hs)
   if not need:return id,old
  url='https://rest.ensembl.org/homology/id/human/'+id+'?'+(';'.join('target_species='+s for s in SP.values()))+';type=orthologues;sequence=cdna;aligned=1;format=full'
  x=getJSON(url)
  result={'species':{},'error':x.get('error')}
  if x.get('data'):
   for sp,name in SP.items():
    hh=[h for h in x['data'][0]['homologies'] if h['target']['species']==name]
    candidates=[]
    for h in hh:
     t=h['target'];s=h['source'];m=mart[sp].get(id,{}).get(t['id'],{})
     r={'geneId':t['id'],'proteinId':t.get('protein_id'),'humanProteinId':s.get('protein_id'),'type':h['type'],'humanIdentity':s.get('perc_id'),'targetIdentity':t.get('perc_id'),'ensemblOmega':h.get('dn_ds'),'confidence':m.get('confidence')}
     if len(hh)==1 and h['type']=='ortholog_one2one' and s.get('align_seq') and t.get('align_seq'):
      r['estimate']=align(s['align_seq'],t['align_seq'],id in atlasids)
      if m.get('confidence')!=1:
       if r['estimate'].get('omega') is not None:r['estimate']['hold']='Orthology confidence not confirmed high by BioMart';r['estimate']['omega']=None
     candidates.append(r)
    result['species'][sp]=candidates
  path.write_text(json.dumps(result,separators=(',',':')))
  return id,result
 results={}
 with cf.ThreadPoolExecutor(max_workers=6) as pool:
  jobs=[pool.submit(retrieve,i) for i in ids]
  for f in cf.as_completed(jobs):
   try:k,x=f.result();results[k]=x
   except Exception as e:print('error',str(e)[:150],flush=True)
   done+=1
   if done%25==0:print('aligned',done,'/',len(ids),flush=True)
 # baseline longitudinal distributions only for unique high-confidence with estimable omega.
 for sp in SP:
  omega=[];dn=[];ds=[];lenRows=[];nPairs=0
  for id in reference:
   h=results.get(id,{}).get('species',{}).get(sp,[])
   if len(h)!=1 or h[0]['type']!='ortholog_one2one' or h[0]['confidence']!=1:continue
   nPairs+=1;est=h[0].get('estimate',{})
   if est.get('omega') is not None:omega.append(est['omega']);dn.append(est['dN']);ds.append(est['dS']);lenRows.append({'humanCodons':est['humanCodons'],'omega':est['omega'],'dN':est['dN'],'dS':est['dS']})
  backgrounds[sp].update({'sampleN':len(reference),'sampleOneToOne':nPairs,'sampleOmegaN':len(omega),'omega':sorted(omega),'dN':sorted(dn),'dS':sorted(ds),'lengthSample':lenRows})
 data={'schema':'brain-protein-evolution-v1','sourceDate':'2026-12-28','ensemblRelease':116,'source':'https://rest.ensembl.org/documentation/info/homology_species_gene_id','mart':'https://www.ensembl.org/biomart/martservice','species':SP,'nuclearCodingGenes':len(allgenes),'baselineSampleN':len(reference),'baselineSeed':'evolution-baseline-v1|','baselineIds':reference,'records':[],'holds':held,'background':backgrounds,'sourceHashes':{f:hashlib.sha256((work/f).read_bytes()).hexdigest() for f in ['genes.tsv','chimp.tsv','gorilla.tsv','macaque.tsv','mouse.tsv']},'notes':{'method':'Nei-Gojobori shortest-path counts with Jukes-Cantor correction, standard nuclear genetic code; exclude stop/ambiguous/gap codons; no lineage-specific or selection claims.','gate':'Unique high-confidence one-to-one; ≥100 codons (windows ≥60), ≥80% comparability in both genes, ≥3 inferred synonymous changes, dS 0.002–1; missing estimates not zero.'}}
 for sym,v in sorted(roster.items()):
  row={**v,'homology':results.get(v['id'],{}).get('species',{}),'error':results.get(v['id'],{}).get('error')}
  data['records'].append(row)
 (out/'evolution-data.json').write_text(json.dumps(data,separators=(',',':'),ensure_ascii=False))
 print('study/context',len([r for r in data['records'] if r['class'] in ('study','context')]),'held',held,'named',len([r for r in data['records'] if r['class']=='reference']),'baseline',len(reference),flush=True)
 print('background',[(s,x['n'],x['sampleOneToOne'],x['sampleOmegaN']) for s,x in backgrounds.items()],flush=True)
 print('omega coverage',[(sp,sum(any(h.get('estimate',{}).get('omega') is not None for h in r['homology'].get(sp,[])) for r in data['records'])) for sp in SP],flush=True)
 print('saved',out/'evolution-data.json',flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--source-dir',required=True);p.add_argument('--output-dir',default='.');p.add_argument('--baseline',type=int,default=220);p.add_argument('--extra');a=p.parse_args();build(a.source_dir,a.output_dir,a.baseline,a.extra)
