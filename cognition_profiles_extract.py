"""Compact aggregate BrainSpan and protein annotations for the expanded cognitive cohorts."""
import argparse,json,collections,re,csv,io,zipfile,statistics,math,hashlib
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--source-dir',required=True);p.add_argument('--output-dir',default='.');a=p.parse_args();D=Path(a.source_dir);O=Path(a.output_dir)
base=json.loads((O/'cognition-data.json').read_text());roster=json.loads((O/'eas-core-genes.json').read_text());u=json.loads((D/'cognition-proteome.json').read_text());existing=json.loads((O/'development-data.json').read_text())
keys=sorted(set(roster['extended'])|set(roster['global']))
up=collections.defaultdict(list);ent=collections.defaultdict(set);ens=collections.defaultdict(set);paths=collections.defaultdict(dict)
for row in u['rows']:
 g=row['Gene Names (primary)'];ac=row['Entry'];up[g].append({'accession':ac,'name':row['Protein names'],'length':int(row['Length']),'massDa':int(row['Mass']),'goProcess':row['Gene Ontology (biological process)'].split('; ') if row['Gene Ontology (biological process)'] else [],'goFunction':row['Gene Ontology (molecular function)'].split('; ') if row['Gene Ontology (molecular function)'] else []})
 ent[g].update(x for x in row['GeneID'].split(';') if x.isdigit())
for row in base['geneTests']:
 if row.get('entrez'):ent[row['gene']].add(row['entrez'])
 if row.get('ensembl'):ens[row['gene']].add(row['ensembl'])
for r in csv.reader(open(D/'cognition-reactome.tsv'),delimiter='\t'):
 ac,k,url,name,ev,sp=r
 z=paths[ac].setdefault(k,{'id':k,'name':name,'codes':[]});z['codes']=sorted(set(z['codes']+[ev]))
for entries in up.values():
 for rec in entries:rec['reactome']=sorted(paths[rec['accession']].values(),key=lambda x:x['name'])
print('gene records',len(keys),'with reviewed exact primary symbol',len(up))
# BrainSpan same source and ten bins as existing atlas. Selected 8 anatomical views; no donor identifiers.
z=zipfile.ZipFile(D/'brainspan-gencode10.zip');rows=list(csv.DictReader(io.TextIOWrapper(z.open('rows_metadata.csv'))));columns=list(csv.DictReader(io.TextIOWrapper(z.open('columns_metadata.csv'))))
byens=collections.defaultdict(list);byent=collections.defaultdict(list);bysym=collections.defaultdict(list)
for r in rows:
 byens[r['ensembl_gene_id']].append(r);byent[r['entrez_id']].append(r);bysym[r['gene_symbol']].append(r)
match={};holds={};data={}
regs=['CORTEX','STC','DFC','VFC','HIP','STR','CBC','AMY']
for g in keys:
 if g in existing['genes']:
  r=existing['genes'][g];data[g]={**{k:r[k] for k in ['row','sourceSymbol','ensembl','entrez','method']},'regions':{k:r['regions'][k] for k in regs}};continue
 ee={r['row_num']:r for x in ens[g] for r in byens[x]};gg={r['row_num']:r for x in ent[g] for r in byent[x]};ss={r['row_num']:r for r in bysym[g]}
 if len(ee)==1 and (not gg or set(ee)&set(gg)):r=next(iter(ee.values()));m='Exact reported Ensembl ID'
 elif len(gg)==1 and not ee:r=next(iter(gg.values()));m='Exact Entrez Gene ID'
 elif ee or gg:holds[g]='Conflicting or multiple stable-ID matches; held';continue
 elif len(ss)==1 and not (ens[g] or ent[g]):r=next(iter(ss.values()));m='Unique historical source symbol; no stable ID supplied'
 elif len(ss)==1 and ent[g] and next(iter(ss.values()))['entrez_id'] in ent[g]:r=next(iter(ss.values()));m='Exact source symbol and Entrez'
 else:holds[g]='No defensible unique source row';continue
 match[g]=(r,m)
# If distinct historical aliases map same source row, explicitly preserve alias mapping; duplicate source values not independent.
reverse=collections.defaultdict(list)
for g,(r,m) in match.items():reverse[r['row_num']].append(g)
cortex={'STC','DFC','VFC','ITC','V1C','IPC','MFC','OFC','A1C','M1C','S1C','M1C-S1C','Ocx','PCx','TCx'}
def stage(x):
 n,u=x.split();n=int(n)
 if u=='pcw':return 0 if n<=9 else 1 if n<=13 else 2 if n<=19 else 3 if n<=26 else 4
 if u=='mos':return 5
 return 6 if n<5 else 7 if n<13 else 8 if n<20 else 9
bins=collections.defaultdict(lambda:collections.defaultdict(list))
for i,x in enumerate(columns):
 a=stage(x['age']);r=x['structure_acronym'];don=x['donor_id']
 if r in regs:bins[r,a][don].append(i)
 if r in cortex:bins['CORTEX',a][don].append(i)
def quant(a,p):
 a=sorted(a);v=(len(a)-1)*p;l=int(v);return a[l]+(a[min(l+1,len(a)-1)]-a[l])*(v-l)
rnd=lambda x:float(f'{x:.5g}')
num=0
for raw in io.TextIOWrapper(z.open('expression_matrix.csv')):
 rid=raw.split(',',1)[0]
 if rid not in reverse:continue
 row=next(csv.reader([raw]));vals=[float(x) for x in row[1:]];assert len(vals)==524 and all(math.isfinite(x) and x>=0 for x in vals);result={}
 for r in regs:
  series=[]
  for a in range(10):
   b=bins.get((r,a),{});d=[statistics.median([vals[i] for i in x]) for x in b.values()]
   series.append([rnd(statistics.median(d)),rnd(quant(d,.25)) if len(d)>1 else None,rnd(quant(d,.75)) if len(d)>1 else None,len(d),sum(map(len,b.values()))] if d else None)
  result[r]=series
 for g in reverse[rid]:
  r,m=match[g];data[g]={'row':int(rid),'sourceSymbol':r['gene_symbol'],'ensembl':r['ensembl_gene_id'],'entrez':r['entrez_id'],'method':m,'regions':result};num+=1
assert num==len(match)
result={'schema':'cognition-profile-v1','source':'BrainSpan gene RPKM Gencode v10; UniProt reviewed human proteome; Reactome v99 human mappings','stages':existing['stages'],'regions':[r for r in existing['regions'] if r['id'] in regs],'nMatched':len(data),'nGenes':len(keys),'nProtein':len(up),'protein':up,'genes':data,'holds':holds,'sourceHashes':{'brainspan':hashlib.sha256((D/'brainspan-gencode10.zip').read_bytes()).hexdigest(),'reactome':hashlib.sha256((D/'cognition-reactome.tsv').read_bytes()).hexdigest()}}
(O/'cognition-profile-data.json').write_text(json.dumps(result,separators=(',',':'),ensure_ascii=False));print('Matched expression',len(data),'held',len(holds),'core EAS matched',len(set(roster['core'])&data.keys()),'core protein',len(set(roster['core'])&up.keys()),'global matched',len(set(roster['global'])&data.keys()),'global protein',len(set(roster['global'])&up.keys()))
