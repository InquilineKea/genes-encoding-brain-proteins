import sys,json,urllib.request,urllib.parse,concurrent.futures,time,os,re
from pathlib import Path
repo=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path.cwd(); os.chdir(Path(sys.argv[2]).resolve()) if len(sys.argv)>2 else None
base=json.loads((repo/'data.json').read_text())['genes'];context=json.loads((repo/'pathway-data.json').read_text())['contextGenes']
known={g['symbol']:g for g in base+context}; inp=json.loads((repo/'eas-core-genes.json').read_text())
core=set(inp['core']);glob=set(inp['global']);want=sorted((core|glob)-set(known))
valid=[x for x in want if isinstance(x,str) and re.fullmatch(r'[A-Za-z0-9_.-]+',x) and not x.isdigit()]
print('core',len(core),'global',len(glob),'novel',len(want),'queryable',len(valid),flush=True)
def get_chunk(gs):
 query=' OR '.join('gene_exact:'+a for a in gs)
 url='https://rest.uniprot.org/uniprotkb/search?'+urllib.parse.urlencode({'query':'organism_id:9606 AND reviewed:true AND ('+query+')','format':'json','fields':'accession,length,mass,sequence,ft_domain,ft_transmem,ft_signal,ft_region,ft_repeat,gene_names,protein_name,xref_ensembl','size':500})
 for i in range(3):
  try:
   with urllib.request.urlopen(url,timeout=40) as f:return gs,json.load(f)['results']
  except Exception:
   if i==2:return gs,[]
   time.sleep(1)
data=json.loads(Path('proteins.json').read_text()); extra=[]
for k,g in known.items():
 if k in core or k in glob:
  # preserve original evidence and add roster flags without overriding name/context.
  extra.append(dict(g,eas=k in core,global2018=k in glob))
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
 for gs,res in ex.map(get_chunk,[valid[i:i+25] for i in range(0,len(valid),25)]):
  by={}
  for p in res:
   pri=set();syn=set()
   for ge in p.get('genes',[]):
    pri.add(ge.get('geneName',{}).get('value',''))
    syn.update(s.get('value','') for s in ge.get('synonyms',[]))
   for x in gs:
    if x in pri:by.setdefault(x,[]).append((0,p))
    elif x in syn:by.setdefault(x,[]).append((1,p))
  for x in gs:
   candidates=by.get(x,[]); best=min((r[0] for r in candidates),default=None);matches=[p for r,p in candidates if r==best]; p=matches[0] if len(matches)==1 else None;name=x; current=x
   if p:
    data[p['primaryAccession']]=p;name=p.get('proteinDescription',{}).get('recommendedName',{}).get('fullName',{}).get('value',x)
    pri=[g.get('geneName',{}).get('value') for g in p.get('genes',[]) if g.get('geneName')]
    if len(pri)==1:current=pri[0]
   extra.append({'symbol':x,'currentSymbol':current,'eas':x in core,'global2018':x in glob,'context':False,'protein':{'name':name,'accession':p['primaryAccession']} if p else None,'proteinMapping':'Unique reviewed UniProt primary name' if p and best==0 else 'Unique reviewed UniProt verified synonym' if p else 'Ambiguous reviewed entries held' if matches else 'No reviewed entry matched'})
  print('mapped chunk',len(gs),len(res),'profiles',len(extra),'protein entries',len(data),flush=True)
for x in set(want)-set(valid):extra.append({'symbol':x,'currentSymbol':x,'eas':x in core,'global2018':x in glob,'context':False,'protein':None,'proteinMapping':'Invalid or non-gene source label: held'})
Path('extra_genes.json').write_text(json.dumps(extra));Path('proteins.json').write_text(json.dumps(data));print('extra',len(extra),'mapped',sum(bool(g.get('protein')) for g in extra),flush=True)
