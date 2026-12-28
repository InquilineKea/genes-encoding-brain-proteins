"""Refresh public source inputs for pathway_extract.py. Never writes donor-level data to repository."""
import argparse,csv,json,urllib.parse,urllib.request,shutil
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--source-dir',required=True);p.add_argument('--atlas',default='data.json');args=p.parse_args()
D=Path(args.source_dir);D.mkdir(parents=True,exist_ok=True)
g=json.loads(Path(args.atlas).read_text());ac=[x['protein']['accession'] for x in g['genes'] if x.get('protein')]
anchors=['SLC17A7','SLC17A6','SYT1','SNAP25','VAMP2','STX1A','GRIA1','GRIA2','GRIA3','GRIA4','GRIN1','GRIN2A','GRIN2B','GRIN2C','SLC1A2','SLC1A3','DLG4','HOMER1','CAMK2A','MAP2','ACTB','TUBB3','RAC1','CDC42','RHOA','ARPC3','ROBO1','SLIT2','NTN1','RELN','L1CAM','NCAM1','NRXN1','NLGN1','SHANK1','SHANK2','GAD1','GAD2','SLC32A1','GABRB2','GABRG2','SLC6A1']
anchors=[x for x in anchors if x not in {a['currentSymbol'] for a in g['genes']}]
def get(u):return urllib.request.urlopen(u,timeout=120)
def download(u,file):
 if not file.exists():
  with get(u) as r, file.open('wb') as f:shutil.copyfileobj(r,f)
download('https://brainspan.org/api/v2/well_known_file_download/267666525',D/'brainspan-gencode10.zip')
download('https://purl.obolibrary.org/obo/go/go-basic.obo',D/'go-basic.obo')
download('https://reactome.org/download/current/ReactomePathwaysRelation.txt',D/'reactome_relations.tsv')
download('https://reactome.org/ContentService/data/database/version',D/'reactome_version.txt')
def query(field,values,extra=''):
 q='organism_id:9606 AND reviewed:true AND ('+' OR '.join(field+':'+v for v in values)+')'
 u='https://rest.uniprot.org/uniprotkb/search?'+urllib.parse.urlencode({'query':q,'format':'json','fields':'accession,gene_names,go_p,go_f,cc_function,xref_ensembl,xref_geneid'+extra,'size':100})
 with get(u) as r:return json.load(r)['results']
for i in range(0,len(ac),25):
 f=D/f'function-{i}.json'
 if not f.exists():f.write_text(json.dumps({'results':query('accession',ac[i:i+25])}))
context=[]
for i in range(0,len(anchors),20):
 f=D/f'context-{i}.json'
 if not f.exists():
  r=query('gene_exact',anchors[i:i+20],',protein_name')
  # For NRXN1 choose the reviewed long alpha representative, excluding the separate beta entry.
  r=[a for a in r if a['primaryAccession']!='P58400'];f.write_text(json.dumps({'results':r}))
 for a in json.loads(f.read_text())['results']:
  names=[x.get('geneName',{}).get('value') for x in a.get('genes',[])]
  k=[x for x in names if x in anchors[i:i+20]]
  if len(k)!=1:continue
  n=a.get('proteinDescription',{}).get('recommendedName',{}).get('fullName',{}).get('value','')
  context.append({'symbol':k[0],'currentSymbol':k[0],'protein':{'accession':a['primaryAccession'],'name':n},'context':True})
assert len(context)==len(anchors)==len({x['symbol'] for x in context})
(D/'context_genes.json').write_text(json.dumps(context))
keep=set(ac)|{a['protein']['accession'] for a in context}
with get('https://reactome.org/download/current/UniProt2Reactome_All_Levels.txt') as r,(D/'reactome_subset.tsv').open('w') as f:
 for ln in r:
  s=ln.decode().rstrip('\n');x=s.split('\t')
  if len(x)==6 and x[0] in keep and x[-1]=='Homo sapiens':f.write(s+'\n')
print('Sources downloaded. Run pathway_extract.py with this source directory.')
