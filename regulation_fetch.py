#!/usr/bin/env python3
"""Fetch public aggregate QTL lists and selected adult-brain H3K27ac super-enhancer
gene associations. No individual genotype, donor data or prediction is included."""
import argparse,collections,csv,gzip,hashlib,io,json,os,pathlib,sys,time,urllib.parse,urllib.request,concurrent.futures
ROOT=pathlib.Path(__file__).resolve().parent
CACHE=pathlib.Path(os.environ.get("BRAIN_REGULATION_CACHE","/tmp/brain-regulation"))
CACHE.mkdir(parents=True,exist_ok=True)
GTEX='https://gtexportal.org/api/v2'
DBS='https://dbsuper.khanlab.bio/api'
TRANS='https://storage.googleapis.com/adult-gtex/bulk-qtl/v8/single-tissue-trans-qtl/'
TISSUES=['Brain_Amygdala','Brain_Anterior_cingulate_cortex_BA24','Brain_Caudate_basal_ganglia','Brain_Cerebellar_Hemisphere','Brain_Cerebellum','Brain_Cortex','Brain_Frontal_Cortex_BA9','Brain_Hippocampus','Brain_Hypothalamus','Brain_Nucleus_accumbens_basal_ganglia','Brain_Putamen_basal_ganglia','Brain_Spinal_cord_cervical_c-1','Brain_Substantia_nigra','Whole_Blood']
def readurl(url):
 req=urllib.request.Request(url,headers={'User-Agent':'research-atlas/1.0','Accept-Encoding':'gzip'})
 with urllib.request.urlopen(req,timeout=90) as r:
  d=r.read()
  return gzip.decompress(d) if r.headers.get('Content-Encoding','').lower()=='gzip' else d
def url(base,path,params):
 return base+path+'?'+urllib.parse.urlencode(params)
def cached_json(name,link):
 path=CACHE/(name+'.json.gz')
 if path.exists():
  return json.loads(gzip.decompress(path.read_bytes()))
 obj=json.loads(readurl(link))
 temp=path.with_suffix('.tmp')
 temp.write_bytes(gzip.compress(json.dumps(obj,separators=(',',':')).encode()))
 temp.replace(path)
 return obj
def gtexfetch(k,t):
 params={'datasetId':'gtex_v10','tissueSiteDetailId':t,'itemsPerPage':20000,'page':0}
 d=cached_json(k+'-'+t,url(GTEX,'/association/'+k,params))
 info=d.get('paging_info',{})
 n=info.get('totalNumberOfItems')
 records=d.get('data',[])
 # Whole list required; avoid partial results if the API changes its limit.
 for p in range(1,int(info.get('numberOfPages',1))):
  records+=cached_json(k+'-'+t+'-page'+str(p),url(GTEX,'/association/'+k,{**params,'page':p}))['data']
 if n is None or n!=len(records):
  raise RuntimeError((k,t,n,len(records)))
 assert all(x.get('datasetId')=='gtex_v10' and x.get('tissueSiteDetailId')==t for x in records)
 return k,t,records
def dbfetch(path,params):
 # Exact response count checked; no implicit truncation.
 tag='db-'+hashlib.sha256((path+json.dumps(params,sort_keys=True)).encode()).hexdigest()[:16]
 allrows=[]
 p=1
 while True:
  j=cached_json(tag+'-'+str(p),url(DBS,path,{**params,'page_size':1000,'page':p}))
  allrows.extend(j['results'])
  if not j['next']:
   if len(allrows)!=j['count']:raise RuntimeError((path,params,j['count'],len(allrows)))
   return allrows
  p+=1
def getbase(extra=None):
 raw=json.loads((ROOT/'data.json').read_text())
 pathway=json.loads((ROOT/'pathway-data.json').read_text())
 dev=json.loads((ROOT/'development-data.json').read_text())['genes']
 genes={x['symbol']:{'symbol':x['symbol'],'currentSymbol':x.get('currentSymbol') or x['symbol'],'cohort':'study','ensembl':dev.get(x['symbol'],{}).get('ensembl'),'entrez':dev.get(x['symbol'],{}).get('entrez')} for x in raw['genes']}
 for x in pathway['contextGenes']:
  g=x['symbol']
  genes[g]={'symbol':g,'currentSymbol':x.get('currentSymbol') or g,'cohort':'context','ensembl':dev.get(g,{}).get('ensembl'),'entrez':dev.get(g,{}).get('entrez')}
 if extra:
  for x in json.loads(pathlib.Path(extra).read_text()):
   g=x['symbol']
   if g not in genes:
    genes[g]={'symbol':g,'currentSymbol':x.get('currentSymbol',g),'cohort':x.get('cohort','expanded'),'ensembl':x.get('ensembl'),'entrez':x.get('entrez'),'idMethod':x.get('idMethod','public roster'),'cohorts':x.get('cohorts',[x.get('cohort','expanded')])}
   else:
    genes[g]['cohorts']=[genes[g]['cohort']]+x.get('cohorts',[x.get('cohort','expanded')])
 # Noncoding ATP2A1-AS1 is not a BrainSpan match, so derive stable gene ID from
 # current Ensembl official lookup (if available); never use fuzzy synonyms.
 for g,x in genes.items():
  if x.get('ensembl') or x['cohort'] not in ['study','context']:continue
  u='https://rest.ensembl.org/lookup/symbol/homo_sapiens/'+urllib.parse.quote(x['currentSymbol'])+'?content-type=application/json'
  try:
   q=json.loads(readurl(u));x['ensembl']=q['id']
  except Exception as e: x['mappingError']=str(e)
 return genes
def compactgt(k,row):
 out={key:row[key] for key in ['gencodeId','geneSymbol','qValue','pValue','empiricalPValue'] if key in row}
 if k=='sgene':
  for q in ['phenotypeId','nPhenotypes','pValueThreshold']:
   if q in row:out[q]=row[q]
 else:
  for q in ['pValueThreshold','log2AllelicFoldChange']:
   if q in row:out[q]=row[q]
 return out
def makedata(extra=None):
 genes=getbase(extra)
 lookup=collections.defaultdict(list)
 for x in genes.values():
  ens=x.get('ensembl')
  if ens:lookup[ens.split('.')[0]].append(x['symbol'])
 # cache and retrieve all 28 significant tables, then select by stable ID
 results={g:{**x,'cisE':{},'cisS':{},'transE':[],'transS':[],'se':[]} for g,x in genes.items()}
 counts={}
 failures=[]
 with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
  fs={ex.submit(gtexfetch,k,t):(k,t) for k in ['egene','sgene'] for t in TISSUES}
  for f in concurrent.futures.as_completed(fs):
   k,t=fs[f]
   try:
    _,_,rows=f.result()
    sig=[r for r in rows if r.get('qValue') is not None and r['qValue']<=.05]
    counts[k+'/'+t]={'apiRows':len(rows),'fdr05Rows':len(sig)}
    for r in sig:
     for g in lookup.get(r['gencodeId'].split('.')[0],[]):
      dst=results[g]['cisE' if k=='egene' else 'cisS']
      z=compactgt(k,r)
      dst.setdefault(t,[]).append(z)
    print(k,t,len(rows),len(sig),flush=True)
   except Exception as e:
    failures.append({'kind':k,'tissue':t,'error':str(e)})
    print('ERROR',k,t,e,flush=True)
 # v8 separate trans-QTL source lists
 transmeta={}
 for letter,kind,prefix in [('e','transE',''),('s','transS','trans_')]:
  filename='GTEx_Analysis_v8_trans_'+letter+'Genes_fdr05.txt'
  p=CACHE/filename
  if not p.exists():p.write_bytes(readurl(TRANS+filename))
  rows=list(csv.DictReader(io.StringIO(p.read_text()),delimiter='\t'))
  for r in rows:
   stable=r[prefix+'gene_id'].split('.')[0]
   for g in lookup.get(stable,[]):results[g][kind].append(r)
  transmeta[kind]={'totalRows':len(rows),'source':TRANS+filename,'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'columns':list(rows[0]) if rows else []}
 # dbSUPER: all adult unperturbed brain H3K27ac experiments eligible; select two
 # lexicographically smallest stable accession IDs per anatomical tissue.
 samples=dbfetch('/samples/',{'organ':'brain'})
 sa={r['identifier']:r for r in samples if r['organism']=='Homo sapiens'}
 experi=dbfetch('/experiments/',{'organ':'brain','assembly':'GRCh38'})
 by=collections.defaultdict(list)
 for x in experi:
  r=sa.get(x['sample'])
  if r and r['sample_class']=='tissue' and r['life_stage']=='adult' and x['target']=='H3K27ac' and not x['is_perturbed']:
   by[r['tissue']].append(x)
 selected=[]
 eligible={k:len(v) for k,v in sorted(by.items())}
 for k,v in sorted(by.items()):
  for x in sorted(v,key=lambda x:x['identifier'])[:2]:
   r=sa[x['sample']]
   selected.append({'id':x['identifier'],'sample':x['sample'],'tissue':k,'lifeStage':'adult','caseAccession':x['case_acc'],'inputAccession':x['input_acc'],'source':x['source_data'],'assembly':'GRCh38','caller':next(y['software_details'] for y in x['assemblies'] if y['name']=='GRCh38')})
 se_lookup={}
 idlist=','.join(x['id'] for x in selected)
 enslist=sorted(lookup)
 associations=[]
 # Compact batches prevent URI length or server list-filter limits.
 for i in range(0,len(enslist),100):
  rows=dbfetch('/gene-associations/',{'ensembl_id':','.join(enslist[i:i+100]),'experiment':idlist,'assembly':'GRCh38'})
  associations.extend(rows)
 # Source identifiers stable; exact coordinates on selected assembly.
 ids=sorted(set(x['super_enhancer'] for x in associations))
 for i in range(0,len(ids),100):
  rows=dbfetch('/super-enhancers/',{'identifier':','.join(ids[i:i+100]),'assembly':'GRCh38'})
  for r in rows:
   assert r['assembly']=='GRCh38' and r['experiment'] in {x['id'] for x in selected}
   se_lookup[r['identifier']]={k:r[k] for k in ['identifier','experiment','chromosome','start','end','length_bp','score','rank','n_constituents','is_super','method']}
 if set(se_lookup)!=set(ids):raise RuntimeError(('missing SE coordinates',len(set(ids)-set(se_lookup))))
 for r in associations:
  for g in lookup.get(r['ensembl_id'].split('.')[0],[]):
   results[g]['se'].append({'associationId':r['id'],'identifier':r['super_enhancer'],'ensemblId':r['ensembl_id'],'name':r['name'],'method':r['method'],'relation':r['relation'],'source':r['source'],'confidence':r['confidence']})
 methods=collections.Counter(r['method'] for r in associations)
 print('dbSUPER',len(eligible),len(selected),len(associations),len(se_lookup),methods,flush=True)
 output={'schema':'brain-regulation-atlas-v1','sourceDate':'2026-12-28','genes':results,'tissues':TISSUES,'gtex':{'dataset':'gtex_v10','api':GTEX,'tables':counts,'failures':failures,'threshold':'gene qValue <= 0.05','source':'https://gtexportal.org/home/datasets/'},'trans':transmeta,'superEnhancer':{'assembly':'GRCh38','database':'dbSUPER 2.0 / ENCODE H3K27ac ROSE2','documentation':'https://dbsuper.khanlab.bio/api/docs','samplePolicy':'First two experiment identifiers alphabetically per eligible adult human unperturbed brain tissue; not a prevalence estimate or exhaustive catalog. All exact stable-gene associations in this panel, as returned by dbSUPER.','eligibleByTissue':eligible,'experiments':selected,'methods':dict(methods),'regions':se_lookup}}
 out=ROOT/'regulation-data.json'
 out.write_text(json.dumps(output,separators=(',',':')))
 print('RESULT',len(results),len([r for r in results.values() if r['cisE']]),len([r for r in results.values() if r['cisS']]),len([r for r in results.values() if r['transE']]),len([r for r in results.values() if r['transS']]),len([r for r in results.values() if r['se']]),out.stat().st_size,len(failures),flush=True)
 return output
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('--extra',help='JSON list of extra locus genes with symbol/ensembl/entrez/cohort')
 a=p.parse_args()
 makedata(a.extra)
