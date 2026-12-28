"""Integrate already-published aggregate public atlas layers, without allele/person-level data."""
import json, re, math, hashlib, collections, statistics
from pathlib import Path
def load(name): return json.loads(Path(name).read_text())
def sid(x): return x.split('.')[0] if isinstance(x,str) and x.startswith('ENSG') else None
def valid(x): return isinstance(x,(float,int)) and math.isfinite(x)
A=load('architecture-data.json'); W=load('protein-workbench-data.json'); R=load('regulation-data.json'); E=load('evolution-data.json'); C=load('cognition-data.json'); P=load('cognition-profile-data.json'); D=load('development-data.json'); M=load('pathway-data.json'); O=load('data.json'); Q=load('eas-core-genes.json')
a={x['symbol']:x for x in A['records']}; w=W['genes']; r=R['genes']; evo={x['symbol']:x for x in E['records']}; orig={x['symbol']:x for x in O['genes']}; profiles={**D['genes'],**P['genes']}
spliceRef=load('splice-perturbation-reference.json')
complexSummary=load('complex-summary-data.json') if Path('complex-summary-data.json').exists() else {'genes':{}}
symbols=sorted(set(a)|set(w)|set(r)|set(orig)|set(Q['extended'])|set(Q['global']))
locs=[('nucleus',r'nuclear|nucleus|nucleolus|chromosom|chromatin'),('soma',r'cytoplasm|cytosol|cytoplasmic|cytoskeleton'),('mito',r'mitochondri'),('er',r'endoplasmic reticulum|golgi'),('membrane',r'plasma membrane|cell membrane|cell surface|basolateral|apical membrane'),('dendrite',r'dendrit|postsynap|spine'),('axon',r'axon|presynap|synaptic vesicle|bouton'),('endo',r'endosom|lysosom|phagosome|autophago'),('outside',r'extracellular|secreted|external side')]
out={}
for g in symbols:
 x=a.get(g,{}); b=w.get(g,{}); q=r.get(g,{}); h=evo.get(g,{}); d=profiles.get(g,{}); o=orig.get(g,{}); ap=x.get('protein') or {}; ag=x.get('gene') or {}; ps=b.get('proteins') or []
 ids={k:v for k,v in [('architecture',sid(ag.get('id'))),('workbench',sid(b.get('ensembl'))),('regulation',sid(q.get('ensembl'))),('evolution',sid(h.get('id'))),('development',sid(d.get('ensembl')))] if v}
 anchor=ids.get('architecture') or ids.get('workbench') or ids.get('regulation') or ids.get('evolution') or ids.get('development')
 conflicts=[k for k,v in ids.items() if v!=anchor]
 # Explicit accession resolution: where multiple proteins exist, require exact architecture accession.
 p=next((z for z in ps if z['accession']==ap.get('accession')),None)
 if p is None and len(ps)==1:p=ps[0]
 p=p or {}
 proteinMismatch=bool(ap.get('accession') and p.get('accession') and ap['accession']!=p['accession'])
 p_ok=not proteinMismatch and 'workbench' not in conflicts
 m=(ag.get('metrics') or (b.get('architecture') if p_ok else {}) or {}); per=ag.get('percentiles') or {}
 z={'name':b.get('name') or x.get('name') or p.get('name') or g,'anchor':anchor,'ids':ids,'held':conflicts,'accession':p.get('accession') or ap.get('accession'),'proteinMismatch':proteinMismatch,'altAccessions':[t['accession'] for t in ps], 'cohorts':[],'metrics':{},'details':{}}
 if g in orig:z['cohorts'].append('original')
 if g in Q['core']:z['cohorts'].append('eas-core')
 if g in Q['extended'] and g not in Q['core']:z['cohorts'].append('eas-extended')
 if g in Q['global']:z['cohorts'].append('global')
 if x.get('context') or q.get('cohort')=='context':z['cohorts'].append('context')
 v=z['metrics']; det=z['details']
 v.update({k:m.get(k) for k in ['canonicalExons','codingTranscripts','extraJunctions','extraDonors','extraAcceptors','spanBp']})
 v['junctionPct']=per.get('extraJunctions');v['transcriptPct']=per.get('codingTranscripts')
 if p_ok:
  v['aaLength']=p.get('length') or ap.get('aaLength')
  v['massKda']=((p.get('massDa') or ap.get('massDa'))/1000) if p.get('massDa') or ap.get('massDa') else None
  v['lengthPct']=(ap.get('percentiles') or {}).get('aaLength')
  v['domains']=ap.get('domainCount')
  ox=p.get('oxidationComposition') or {};v['sulfurPct']=ox.get('sulfurPercentile');v['trpPct']=ox.get('trpPercentile');v['sulfurFraction']=ox.get('sulfurFraction')*100 if valid(ox.get('sulfurFraction')) else None
  det['oxidation']=ox
  t=p.get('turnover') or [];det['turnover']=t
  if len(t)==1:
   t=t[0];v['halfLife']=t.get('averageDays');v['corticalHalfLife']=t.get('corticalDays');v['motorHalfLife']=t.get('motorDays');v['turnoverPct']=(t['rank']-1)/(W['meta']['sources']['turnover']['n']-1)*100 if valid(t.get('rank')) else None
   for k,j in [('corticalRate','corticalHalfLife'),('motorRate','motorHalfLife'),('turnoverRate','halfLife')]:v[k]=math.log(2)/v[j] if valid(v.get(j)) and v[j]>0 else None
   v['conditionLog2Ratio']=math.log2(v['motorHalfLife']/v['corticalHalfLife']) if valid(v.get('corticalHalfLife')) and valid(v.get('motorHalfLife')) and v['corticalHalfLife']>0 and v['motorHalfLife']>0 else None
  loc=[d['term'] for d in b.get('localization',[]) if d.get('term')]
  loc += (p.get('goCC') or '').split('; ')
  loc += [s.strip() for s in re.split('[.;]',re.sub(r'\{[^{}]*\}','',(p.get('location') or '').removeprefix('SUBCELLULAR LOCATION: '))) if len(s.strip())<180]
  loc=list(dict.fromkeys(s.lower() for s in loc if s.strip()))
  det['loc']={k:sum(bool(re.search(pattern,s,re.I)) for s in loc) for k,pattern in locs} if loc else {}
  det['locTerms']=len(loc)
  det['function']=p.get('function') or ''
 if 'workbench' not in conflicts:
  s=b.get('srsf1') or {}
  det['srsf1']={k:{'tested':z['tested'],'significant':z['significant'],'maxAbs':max((abs(t['deltaPSI'])*100 for t in z['events']),default=None)} for k,z in s.items()}
  for k,cell in [('k562','K562'),('hepg2','HepG2')]:
   u=det['srsf1'].get(cell);v[k+'N']=u['tested'] if u else None;v[k+'Sig']=u['significant'] if u else None;v[k+'Max']=u['maxAbs'] if u else None
  # 0 means tested but no event passes both cutoffs, not no biological sensitivity.
  v['srsf1Sig']=sum(z['significant'] for z in s.values()) if s else None
  v['srsf1Tested']=sum(z['tested'] for z in s.values()) if s else None
  v['srsf1Max']=max((abs(t['deltaPSI'])*100 for z in s.values() for t in z['events']),default=None)
  det['srsf1Matched']={}
  for cell,k in [('K562','k562'),('HepG2','hepg2')]:
   if cell not in s:continue
   n=s[cell]['tested'];rate=s[cell]['significant']/n if n else None
   peers=[x[2]/x[1] for x in spliceRef['cellLines'][cell]['rows'] if not x[3] and n/2<=x[1]<=n*2 and x[1]>0]
   if rate is not None:
    pct=100*(sum(x<rate for x in peers)+.5*sum(x==rate for x in peers))/len(peers) if len(peers)>=30 else None
    v[k+'MatchedPct']=pct;det['srsf1Matched'][cell]={'n':len(peers),'rate':rate,'median':statistics.median(peers) if peers else None,'percentile':pct}

 if ag:
  det['hars']={k:{'overlap':u['overlapCount'],'promoter':u['promoterCount'],'nearest':u.get('nearest')} for k,u in ag.get('hars',{}).items()}
  v['harOverlap']=sum(u['overlapCount'] for u in ag.get('hars',{}).values())
  det['tf']=[{'tf':t['tf'],'status':t.get('status'),'activationRefs':len(t.get('activationRefs',[])),'repressionRefs':len(t.get('repressionRefs',[]))} for t in x.get('tf',[])]
  v['activationTF']=sum(t['activationRefs']>0 for t in det['tf'])
 if q and 'regulation' not in conflicts and ids.get('regulation'):
  det['cisE']=sorted(k for k in q.get('cisE',{}) if k.startswith('Brain_'));det['cisS']=sorted(k for k in q.get('cisS',{}) if k.startswith('Brain_'))
  v['brainE']=len(det['cisE']);v['brainS']=len(det['cisS']);v['se']=len(set(t['identifier'] for t in q.get('se',[])));v['transE']=len(q.get('transE',[]));v['transS']=len(q.get('transS',[]))
 if h and 'evolution' not in conflicts:
  det['evolution']={}
  for sp,zs in h.get('homology',{}).items():
   if len(zs)!=1 or zs[0].get('type')!='ortholog_one2one' or zs[0].get('confidence')!=1:continue
   u=zs[0];est=u.get('estimate') or {};v[sp+'Identity']=u.get('humanIdentity');v[sp+'Omega']=est.get('omega') if not est.get('hold') else None
   det['evolution'][sp]={'geneId':u.get('geneId'),'humanProteinId':u.get('humanProteinId'),'codons':est.get('alignedCodons'),'dN':est.get('dN'),'dS':est.get('dS'),'hold':est.get('hold')}
 if d and 'development' not in conflicts:
  det['development']={k:z for k,z in d.get('regions',{}).items() if k in ['CORTEX','DFC','STC','VFC','HIP','STR','CBC','AMY']}
  cx=det['development'].get('CORTEX',[])
  if len(cx)==10:
   pre=[u[0] for u in cx[:5] if u and valid(u[0])];post=[u[0] for u in cx[5:] if u and valid(u[0])]
   if pre and post:
    v['prenatalMedian']=statistics.median(pre); v['adultRpkm']=cx[-1][0] if cx[-1] else None
    # median of bin medians, not pooled donor estimate
    v['postnatalMedian']=statistics.median(post)
 det['modules']=[t['name'] for t in M['groups'] if g in t['members']]
 # Exact accession pathway membership, from both source-specific extracts, not a PPI edge.
 pr={}
 for record in P.get('protein',{}).get(g,[]):
  if record.get('accession')==z['accession'] and not proteinMismatch:
   for t in record.get('reactome',[]):pr[t['id']]={'id':t['id'],'name':t['name'],'codes':t.get('codes',[])}
 og=M['genes'].get(g,{})
 if og.get('accession')==z['accession'] and not proteinMismatch:
  for k,vv in og.get('pathways',{}).items():
   code=vv if isinstance(vv,list) else [vv] if isinstance(vv,str) else []
   pr.setdefault(k,{'id':k,'name':M['pathways'][k]['name'],'codes':code})
 det['reactome']=sorted(pr.values(),key=lambda t:t['id'])
 v['reactomeCount']=len(pr) if any(x.get('accession')==z['accession'] for x in P.get('protein',{}).get(g,[])) or og.get('accession')==z['accession'] and bool(z['accession']) else None
 det['easDirect']=[{'study':t['study'],'phenotype':t['phenotype'],'p':t['p'],'type':t.get('method',t.get('kind'))} for t in C['geneTests'] if t['gene']==g and t.get('tier')=='gene']
 det['easLead']=[{'study':t['study'],'phenotype':t['phenotype'],'p':t['p'],'snp':t['snp'],'type':t['kind']} for t in C['variants'] if g in t['genes'] and t.get('lead')]
 det['globalTests']=[t['p'] for t in C['davies']['genes'] if t['gene']==g]
 det['originalEvidence']=[k for k in ['common2017','rare2026','morph2023'] if o.get(k)]
 cx=complexSummary['genes'].get(g,{})
 if cx.get('accession')==z.get('accession') and z.get('accession'):
  for k in ['complexCount','physicalCount','maxDistinct','maxKnownCopies','coMembers','physicalCoMembers','maxKnownMassKda','exactPdbCount','maxPdbProteinChains']:v[k]=cx.get(k)
  det['complex']={'ids':cx.get('ids',[]),'structures':cx.get('structures',[]),'sourceSubunitAvailable':bool(cx.get('sourceSubunit')),'percentiles':cx.get('percentiles',{})}
 z['coverage']={'sequence':valid(v.get('aaLength')),'architecture':valid(v.get('canonicalExons')),'turnover':valid(v.get('halfLife')),'oxidation':valid(v.get('sulfurPct')),'srsf1':valid(v.get('srsf1Tested')),'regulation':valid(v.get('brainE')),'evolution':valid(v.get('chimpIdentity')) or valid(v.get('mouseIdentity')),'development':bool(det.get('development')),'localization':bool(det.get('locTerms'))}
 out[g]=z
sourcefiles=['architecture-data.json','protein-workbench-data.json','regulation-data.json','evolution-data.json','cognition-data.json','cognition-profile-data.json','development-data.json','pathway-data.json','data.json','eas-core-genes.json','splice-perturbation-reference.json']+(['complex-summary-data.json'] if Path('complex-summary-data.json').exists() else [])
meta={'schema':'integrated-molecular-evidence-v1','sourceHashes':{f:hashlib.sha256(Path(f).read_bytes()).hexdigest() for f in sourcefiles},'stages':P['stages'],'locationBackground':W['meta']['locationBackground'],'turnoverReference':W['meta']['sources']['turnover'],'reference':A['meta']['background'],'counts':{k:sum(z['coverage'][k] for z in out.values()) for k in next(iter(out.values()))['coverage']},'conflicts':sum(bool(z['held'] or z['proteinMismatch']) for z in out.values())}
Path('comparison-data.json').write_text(json.dumps({'meta':meta,'genes':out},ensure_ascii=False,separators=(',',':')))
print('rows',len(out),'coverage',meta['counts'],'identifier holds',meta['conflicts'])
