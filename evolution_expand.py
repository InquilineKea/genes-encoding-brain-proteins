"""Expand source symbol roster with cached public Compara identity and bounded alignment retrieval.
Preserve all validated original alignments. No invented dN/dS for identity-only rows."""
import argparse,json,collections,hashlib,concurrent.futures as cf,math
from pathlib import Path
from evolution_extract import read_tsv,SP,CHRS,getJSON,align
p=argparse.ArgumentParser();p.add_argument('--source-dir',required=True);p.add_argument('--alignment-budget',default=64,type=int);a=p.parse_args()
W=Path(a.source_dir);D=json.load(open('evolution-data.json'));Q=json.load(open('eas-core-genes.json'));C=json.load(open('comparison-data.json'));A=json.load(open('architecture-data.json'));R=json.load(open('regulation-data.json'));w=json.load(open('protein-workbench-data.json'))['genes'];M={z['symbol']:z for z in A['records']};roster={r['symbol']:r for r in D['records']}
genes={v[0]:(v[1],v[2]) for v in read_tsv(W/'genes.tsv') if len(v)>=4 and v[2] in CHRS};symbols=collections.defaultdict(list)
for g,(s,c) in genes.items():symbols[s].append(g)
mart={}
for sp in SP:
 z=collections.defaultdict(dict)
 for v in read_tsv(W/(sp+'.tsv')):
  if len(v)!=6 or v[0] not in genes or not v[1]:continue
  try:r={'geneId':v[1],'type':v[2],'targetIdentity':float(v[3]),'humanIdentity':float(v[4]),'confidence':int(v[5]),'identitySource':'Ensembl BioMart v116; no aligned CDS retrieved'}
  except ValueError:continue
  z[v[0]][v[1]]=r
 mart[sp]=z
new=[]
for g,z in sorted(C['genes'].items()):
 if g in roster or g in D['holds']:continue
 cur=M.get(g,{}).get('currentSymbol') or w.get(g,{}).get('currentSymbol') or R['genes'].get(g,{}).get('currentSymbol') or g
 ids=symbols[cur];anchor=z.get('anchor')
 if len(ids)!=1 or (anchor in genes and anchor!=ids[0]):
  D['holds'][g]={'currentSymbol':cur,'hold':'No unique current protein-coding primary-chromosome gene, or stable identifier conflicts with unique symbol mapping.'};continue
 id=ids[0]
 cls='global2018' if g in Q['global'] else 'eastExtended' if g in Q['extended'] else 'other'
 row={'symbol':g,'currentSymbol':cur,'id':id,'chromosome':genes[id][1],'class':cls,'alsoEAS':g in Q['core'],'mapping':'Unique current primary coding gene by exact source/current symbol; BioMart protein identity initially only','homology':{sp:list(mart[sp].get(id,{}).values()) for sp in SP},'error':None,'identityOnly':True}
 roster[g]=row;new.append(row)
# Prioritize additional actual CDS comparisons, not the most numerous source genes. Deterministic ties.
def priority(r):
 z=C['genes'][r['symbol']];v=z['metrics'];t=v.get('turnoverPct') or 0;s=v.get('sulfurPct') or 0;hits=v.get('srsf1Sig') or 0
 return (int(t>=90 and s>=75), int(hits>0), hits, int(r['class']=='global2018'), v.get('junctionPct') or 0)
candidates=[r for r in roster.values() if r.get('identityOnly') and not r.get('alignmentError') and any(len(hs)==1 and hs[0].get('type')=='ortholog_one2one' and hs[0].get('confidence')==1 for hs in r['homology'].values())]
chosen=sorted(candidates,key=lambda r:(priority(r),r['symbol']),reverse=True)[:max(0,min(a.alignment_budget,800))]
cache=W/'aligned';cache.mkdir(exist_ok=True)
def fetch(r):
 id=r['id'];path=cache/(id+'.json')
 if path.exists():
  raw=json.loads(path.read_text())
  if raw.get('species') and any(h.get('estimate',{}).get('windows') for hs in raw['species'].values() for h in hs):return r['symbol'],raw
 url='https://rest.ensembl.org/homology/id/human/'+id+'?'+';'.join('target_species='+s for s in SP.values())+';type=orthologues;sequence=cdna;aligned=1;format=full'
 x=getJSON(url,tries=1,timeout=20);out={'species':{},'error':x.get('error')}
 if x.get('data'):
  for sp,name in SP.items():
   hs=[h for h in x['data'][0]['homologies'] if h['target']['species']==name];rr=[]
   for h in hs:
    t=h['target'];s=h['source'];m=mart[sp].get(id,{}).get(t['id'],{})
    z={'geneId':t['id'],'proteinId':t.get('protein_id'),'humanProteinId':s.get('protein_id'),'type':h['type'],'humanIdentity':s.get('perc_id'),'targetIdentity':t.get('perc_id'),'ensemblOmega':h.get('dn_ds'),'confidence':m.get('confidence'),'identitySource':'Ensembl REST Compara aligned cDNA'}
    if len(hs)==1 and h['type']=='ortholog_one2one' and s.get('align_seq') and t.get('align_seq'):
     z['estimate']=align(s['align_seq'],t['align_seq'],True)
     if m.get('confidence')!=1 and z['estimate'].get('omega') is not None:z['estimate']['omega']=None;z['estimate']['hold']='Orthology confidence not confirmed high by BioMart'
    rr.append(z)
   out['species'][sp]=rr
 if out['species']:path.write_text(json.dumps(out,separators=(',',':')))
 return r['symbol'],out
done=0;success=0
with cf.ThreadPoolExecutor(max_workers=4) as pool:
 for f in cf.as_completed([pool.submit(fetch,r) for r in chosen]):
  try:
   sym,x=f.result();row=roster[sym]
   if x.get('species'):
    # Preserve BioMart identity when REST cannot return a species; never fabricate aligned CDS.
    for sp,hs in x['species'].items():
     if hs:row['homology'][sp]=hs
    row['identityOnly']=not any(h.get('estimate') for hs in row['homology'].values() for h in hs);row['mapping']='Unique current primary coding gene; BioMart identity and bounded Compara aligned CDS when returned';success+=not row['identityOnly']
   else:row['alignmentError']=x.get('error')
  except Exception as e:print('alignment error',str(e)[:120],flush=True)
  done+=1
  if done%10==0:print('alignment checks',done,'/',len(chosen),'with CDS',success,flush=True)
# Remove expanded atlas genes from standard identity background and the fixed original dN/dS sample.
exclude={r['id'] for r in roster.values() if r['class']!='reference'}
old_ref=D['baselineIds'];reference=[id for id in old_ref if id not in exclude];D['baselineIds']=reference;D['baselineSampleN']=len(reference)
for sp in SP:
 vals=[]
 for id,h in mart[sp].items():
  if id in exclude:continue
  one=[r for r in h.values() if r['type']=='ortholog_one2one' and r['confidence']==1]
  if len(one)==1 and len(h)==1:vals.append(one[0]['humanIdentity'])
 b=D['background'][sp];b['n']=len(vals);b['humanIdentity']=sorted(vals);omega=[];dn=[];ds=[];lengths=[];nPairs=0
 for id in reference:
  pth=cache/(id+'.json')
  if not pth.exists():continue
  h=json.load(open(pth)).get('species',{}).get(sp,[])
  if len(h)!=1 or h[0]['type']!='ortholog_one2one' or h[0]['confidence']!=1:continue
  nPairs+=1;est=h[0].get('estimate',{})
  if est.get('omega') is not None:omega.append(est['omega']);dn.append(est['dN']);ds.append(est['dS']);lengths.append({'humanCodons':est['humanCodons'],'omega':est['omega'],'dN':est['dN'],'dS':est['dS']})
 b.update({'sampleN':len(reference),'sampleOneToOne':nPairs,'sampleOmegaN':len(omega),'omega':sorted(omega),'dN':sorted(dn),'dS':sorted(ds),'lengthSample':lengths})
D['records']=sorted(roster.values(),key=lambda r:r['symbol'])
prev=D.get('expansion',{});D['expansion']={'added':prev.get('added',0)+len(new),'alignedRequestBudget':prev.get('alignedRequestBudget',0)+len(chosen),'alignedNew':prev.get('alignedNew',0)+success,'priority':'slow-turnover/sulfur intersection, measured SRSF1 event count, measured cognition, annotation complexity; deterministic symbol ties','referenceSampleOriginal':prev.get('referenceSampleOriginal',len(old_ref)),'referenceSampleAfterExcludingExpandedAtlas':len(reference),'notes':'Identity-only records use cached BioMart, not a computed dN/dS. No lineage-specific rate claim. Original fixed reference sample filtered to remove overlaps with expanded roster, not resampled.'}
Path('evolution-data.json').write_text(json.dumps(D,separators=(',',':'),ensure_ascii=False))
print('added',len(new),'actual alignment returns',success,'records',len(roster),'held',len(D['holds']),'background sample',len(reference),flush=True)
