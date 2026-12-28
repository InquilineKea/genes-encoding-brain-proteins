#!/usr/bin/env python3
"""Map public study rosters to HGNC approved symbols. No positional or fuzzy matching."""
import csv,io,urllib.request,collections,json,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parent
HGNC='https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt'
raw=json.loads((ROOT/'eas-core-genes.json').read_text())
cohorts=collections.defaultdict(list)
for key,c in [('core','eas-core'),('extended','eas-extended'),('global','global-2018')]:
 for s in raw[key]:
  cohorts[str(s)].append(c)
with urllib.request.urlopen(HGNC,timeout=60) as r:
 reader=csv.DictReader(io.TextIOWrapper(r,encoding='utf-8'),delimiter='\t')
 approved={}
 alias=collections.defaultdict(list)
 for x in reader:
  if x['status']!='Approved':continue
  q={'currentSymbol':x['symbol'],'ensembl':x.get('ensembl_gene_id') or None,'entrez':x.get('entrez_id') or None,'hgnc':x['hgnc_id'],'locusType':x['locus_type']}
  approved[x['symbol']]=q
  for s in (x.get('prev_symbol') or '').split('|'):
   if s:alias[s].append(q)
out=[]
for g,cs in sorted(cohorts.items()):
 match=None
 if g in approved:
  match={**approved[g],'idMethod':'HGNC approved symbol'}
 elif len(alias.get(g,[]))==1:
  match={**alias[g][0],'idMethod':'HGNC unique previous symbol'}
 else:
  match={'currentSymbol':g,'ensembl':None,'entrez':None,'idMethod':'Unresolved exact symbol or previous symbol'}
 out.append({'symbol':g,'cohort':cs[0],'cohorts':cs,**match})
print('mapped',sum(x['ensembl'] is not None for x in out),'total',len(out),'unavailable',[x['symbol'] for x in out if x['ensembl'] is None])
(ROOT/'regulation-roster.json').write_text(json.dumps(out,separators=(',',':')))
