import sys,json,urllib.request,urllib.parse,concurrent.futures,time,os
from pathlib import Path
repo=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path.cwd(); os.chdir(Path(sys.argv[2]).resolve()) if len(sys.argv)>2 else None
base=json.loads((repo/'data.json').read_text())['genes'];context=json.loads((repo/'pathway-data.json').read_text())['contextGenes']
extra=json.loads(Path('extra_genes.json').read_text()) if Path('extra_genes.json').exists() else []
rows={g['symbol']:g for g in base+context+extra}
acc=sorted({v['protein']['accession'] for v in rows.values() if v.get('protein') and v['protein'].get('accession')})
def chunk(a):
 q=' OR '.join('accession:'+x for x in a)
 url='https://rest.uniprot.org/uniprotkb/search?'+urllib.parse.urlencode({'query':'('+q+')','format':'json','fields':'accession,length,mass,sequence,ft_domain,ft_transmem,ft_signal,ft_region,ft_repeat,gene_names,protein_name,xref_ensembl','size':100})
 for k in range(3):
  try:
   with urllib.request.urlopen(url,timeout=35) as f:return json.load(f)['results']
  except Exception:
   if k==2:raise
   time.sleep(1)
data={}
# reuse snapshot when adding later extra records
p=Path('proteins.json')
if p.exists():data=json.loads(p.read_text())
todo=[a for a in acc if a not in data]
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
 for r in ex.map(chunk,[todo[i:i+30] for i in range(0,len(todo),30)]):
  data.update({x['primaryAccession']:x for x in r}); print('chunk done',len(data),flush=True)
p.write_text(json.dumps(data)); print('total',len(data),'missing',sorted(set(acc)-set(data)),flush=True)
