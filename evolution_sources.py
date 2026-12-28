import urllib.request as u, urllib.parse as p, concurrent.futures as cf,os,json
from pathlib import Path
import argparse
p=argparse.ArgumentParser();p.add_argument('--source-dir',required=True);a=p.parse_args();Path(a.source_dir).mkdir(parents=True,exist_ok=True);os.chdir(a.source_dir)
base='https://www.ensembl.org/biomart/martservice?'
def fetch(name,items):
 q='<Query virtualSchemaName="default" formatter="TSV" header="0" uniqueRows="1" count="" datasetConfigVersion="0.6" completionStamp="1"><Dataset name="hsapiens_gene_ensembl" interface="default"><Filter name="biotype" value="protein_coding"/>'+''.join('<Attribute name="'+s+'"/>' for s in items)+'</Dataset></Query>'
 d=u.urlopen(base+p.urlencode({'query':q}),timeout=65).read().decode()
 if 'Query ERROR' in d or not d.rstrip().endswith('[success]'):raise Exception(name+' '+d[-500:])
 d=d.rstrip().removesuffix('[success]').strip('\n')
 Path(name+'.tsv').write_text(d+'\n');print(name,len(d.splitlines()),len(d),flush=True)
 return name
work=[('genes',['ensembl_gene_id','external_gene_name','chromosome_name','gene_biotype'])]
for k,h in [('chimp','ptroglodytes_homolog_'),('gorilla','ggorilla_homolog_'),('macaque','mmulatta_homolog_'),('mouse','mmusculus_homolog_')]:
 work.append((k,['ensembl_gene_id',h+'ensembl_gene',h+'orthology_type',h+'perc_id',h+'perc_id_r1',h+'orthology_confidence']))
with cf.ThreadPoolExecutor(max_workers=3) as pool:
 for f in cf.as_completed([pool.submit(fetch,*x) for x in work]):
  try:print('OK',f.result(),flush=True)
  except Exception as e:print('FAIL',e,flush=True)
