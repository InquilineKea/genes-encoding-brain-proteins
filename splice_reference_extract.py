"""Reference rMATS per-gene event-count distributions from archived ENCODE source files."""
import json,csv,tarfile,io,math,hashlib,collections,sys
from pathlib import Path
root=Path(sys.argv[1]);w=json.load(open('protein-workbench-data.json'));atlas={g['ensembl'] for g in w['genes'].values() if g.get('ensembl')}
sources={'K562':'ENCFF707RAF','HepG2':'ENCFF651GFP'};result={}
for cell,a in sources.items():
 rows=collections.defaultdict(lambda:[0,0,collections.defaultdict(lambda:[0,0])]);p=root/(a+'.tar.gz')
 with tarfile.open(p) as t:
  for m in t.getmembers():
   if not m.isfile() or 'JunctionCountOnly' not in m.name:continue
   typ=Path(m.name).name.split('.')[0]
   for r in csv.DictReader(io.TextIOWrapper(t.extractfile(m)),delimiter='\t'):
    try:f=float(r['FDR']);d=float(r['IncLevelDifference'])
    except ValueError:continue
    if not math.isfinite(f) or not math.isfinite(d):continue
    id=r['GeneID'].split('.')[0];z=rows[id];z[0]+=1;z[2][typ][0]+=1
    if f<=.05 and abs(d)>=.1:z[1]+=1;z[2][typ][1]+=1
 result[cell]={'source':a,'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'rows':[[g,n,s,g in atlas,dict(types)] for g,(n,s,types) in sorted(rows.items())]}
 print(cell,len(rows),'genes',sum(r[0] for r in rows.values()),'tested rows',sum(r[1] for r in rows.values()),'passing')
json.dump({'schema':'srsf1-event-count-reference-v1','fields':['ensembl','tested','significant','atlas','eventTypeCounts'],'cellLines':result},open('splice-perturbation-reference.json','w'),separators=(',',':'))
