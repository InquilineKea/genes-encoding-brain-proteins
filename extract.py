import csv, json, math, re, zipfile, xml.etree.ElementTree as E, urllib.parse, urllib.request, os, datetime
from pathlib import Path
n='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
z=zipfile.ZipFile('sniekers1.docx');doc=E.fromstring(z.read('word/document.xml'))
paras=[''.join(x.text or '' for x in q.iter(n+'t')) for q in doc.findall('.//'+n+'p')]
start=paras.index('Gene Summaries for implicated genes')
old=[x.strip() for x in paras[start:] if re.fullmatch(r'[A-Z][A-Z0-9.\-]+',x.strip())]
assert len(old)==52,old
rare_txt="""IGF1R|C|PTV|SKAT-O|57|27||6.9e-13|DDG2P|0
ANKRD12|C|PTV|burden|154|74|-0.499|6.8e-11|prior cognitive|1
KCNMA1|O|PTV+missense|burden|108|108|-0.523|9.6e-11|DDG2P|1
CACNA1A|C|PTV|SKAT-O|47|29||1.9e-9|DDG2P|0
TNRC6B|C|PTV|SKAT-O|61|30||5.1e-8|DDG2P|1
ADGRB2|C|PTV|burden|71|35|-0.622|5.4e-8|prior cognitive|0
KDM5B|C|PTV|SKAT-O|219|111||6.1e-8|DDG2P|1
GIGYF1|C|PTV|burden|103|64|-0.505|7.7e-8|DDG2P|0
ATP1A1|C|PTV+missense|SKAT-O|122|71||2.6e-7|DDG2P|0
TLK1|C|PTV|SKAT-O|28|15||2.8e-7|not DDG2P; prior limited|0
SLC8A1|C|PTV|burden|19|9|-1.096|5.1e-7|prior cognitive|0
SPTBN2|C|PTV|burden|139|75|-0.403|5.3e-7|DDG2P|0
PPFIA3|C|PTV|burden|23|15|-0.972|8.8e-7|DDG2P|0
MYCBP2|C|PTV+missense|burden|169|107|-0.302|1.2e-6|DDG2P (limited)|0
IPO9|C|PTV|SKAT-O|25|17||1.3e-6|not DDG2P; no clear prior link|0
CACNA1E|C|PTV|SKAT-O|41|24||1.4e-6|DDG2P|0
ANK3|C|PTV|burden|76|40|-0.524|1.7e-6|not DDG2P; prior limited|0
RB1CC1|C|PTV|SKAT-O|47|22||2.0e-6|not DDG2P; prior limited|0
RC3H2|C|PTV|burden|32|18|-0.796|2.1e-6|prior cognitive|0
DPP8|C|PTV+missense|burden|62|33|-0.507|2.3e-6|not DDG2P; no clear prior link|0
CHD9|C|PTV|SKAT-O|78|44||3.6e-6|not DDG2P; prior limited|0
BCAS3|C|PTV|SKAT-O|69|38||3.8e-6|DDG2P|0
NF1|C|PTV|SKAT-O|121|69||4.01e-6|DDG2P|0
ROBO2|C|PTV|burden|49|26|-0.621|4.7e-6|not DDG2P; prior limited|0
GABRA2|C|PTV+missense|SKAT-O|80|49||4.8e-6|DDG2P|0
PCLO|O|PTV|burden|45|45|-0.706|4.9e-6|not DDG2P; prior limited|1"""
rare={}
for ln in rare_txt.splitlines():
 g,ft,mask,test,nc,no,b,p,prior,obs=ln.split('|')
 rare[g]={'phenotype':'Combined' if ft=='C' else 'Observed','mask':mask,'test':test,'carriers':int(nc),'observedCarriers':int(no),'betaSD':float(b) if b else None,'p':float(p),'prior':prior,'observedSignificant':obs=='1'}
assert len(rare)==26 and sum(x['observedSignificant'] for x in rare.values())==5 and sum(x['prior'].startswith('DDG2P') for x in rare.values())==14
z=zipfile.ZipFile('goriounova-source.xlsx'); ns={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
ss=[''.join(x.itertext()) for x in E.fromstring(z.read('xl/sharedStrings.xml'))]
def rows(idx):
 r=E.fromstring(z.read(f'xl/worksheets/sheet{idx}.xml'))
 for row in r.findall('.//s:row',ns):
  out={}
  for c in row.findall('s:c',ns):
   v=c.findtext('s:v',None,ns)
   if v is not None: out[re.match('[A-Z]+',c.attrib['r'])[0]]=ss[int(v)] if c.attrib.get('t')=='s' else v
  yield out
morph={}
for idx,kind in [(13,'tdl'),(21,'ap')]:
 for row in list(rows(idx))[1:]:
  if not row.get('A') or not re.fullmatch("[A-Z][A-Z0-9]+",row['A'].strip("'")):continue
  g=row['A'].strip("'");r2=float(row['B']);t=float(row['D']);p=float(row['C']);m=morph.setdefault(g,{})
  m[kind]={'r':math.copysign(math.sqrt(r2),t),'r2':r2,'p':p,'t':t,'set':row['E'].replace('IQ','Intelligence')}
assert sum('tdl' in v for v in morph.values())==42 and sum('ap' in v for v in morph.values())==33 and len(morph)==62
phen={}
labels=['LTK','L2 FREM3','L3 FREM3','GLP2R','CARM1P1','COL22A1']
for idx,kind in [(6,'tdl'),(14,'ap')]:
 phen[kind]={k:[] for k in labels}
 for row in list(rows(idx))[2:]:
  for col,key in zip('ABCDEF',labels):
   try:v=float(row[col]);assert math.isfinite(v);phen[kind][key].append(v)
   except (ValueError,KeyError,AssertionError):pass
print('phenotype group sample totals', {k:{b:len(v) for b,v in x.items()} for k,x in phen.items()})
assert [len(v) for v in phen['tdl'].values()]==[25,38,20,11,6,10]
assert [len(v) for v in phen['ap'].values()]==[53,85,53,27,14,26]
syngo={}
for row in list(rows(22))[3:]:
 if row.get('A') and row.get('F'):
  term=row['A'].strip();names=re.findall(r'[A-Z][A-Z0-9]+',row['F'].split('"')[1]) if '"' in row['F'] else []
  for g in names:syngo.setdefault(g,[]).append(term.title())
allgenes=sorted(set(old)|set(rare)|set(morph))
alias={'CCDC101':'SGF29','SEPT3':'SEPTIN3','SEPT4':'SEPTIN4','EFTUD1':'EFL1','FAM109B':'PHETA2','TROVE2':'RO60'}
loc_patterns=[('spine',r'dendritic spine|spine head|spine neck'),('ais',r'axon initial segment'),('terminal',r'presynap|axon terminal|synaptic vesicle|synaptic bouton|active zone|terminal bouton'),('dendrite',r'dendrit|postsynap'),('axon',r'axon|growth cone|node of ranvier'),('soma',r'neuronal cell body|neuron cell body|perikaryon'),('nucleus',r'nucle(us|ar|oplasm|ol|osome)|chromatin|chromosome'),('organelles',r'mitochond|endoplasmic reticulum|golgi|lysosom|endosom|autophag|ribosom|proteasom|cytosolic ribosome'),('membrane',r'plasma membrane|cell membrane|cell surface|extracellular matrix|extracellular region|secreted|cell junction'),('cytoplasm',r'cytoplasm|cytosol|cytoskeleton|microtubul|actin cytoskeleton')]
experimental={'EXP','IDA','IPI','IMP','IGI','IEP','HTP','HDA','HMP','HGI','HEP'}
def classify(term):
 s=term.lower().replace('c:','',1)
 return [key for key,pat in loc_patterns if re.search(pat,s)]
def evidence(evs):
 return [{'code':x.get('evidenceCode',''),'source':x.get('source',''),'id':x.get('id','')} for x in evs]
def parse_item(a):
 p=a.get('proteinDescription',{}).get('recommendedName',{}).get('fullName',{}).get('value')
 if not p:
  alt=a.get('proteinDescription',{}).get('submissionNames',[]) or a.get('proteinDescription',{}).get('alternativeNames',[])
  p=alt[0].get('fullName',{}).get('value','') if alt else ''
 l=[]
 for c in a.get('comments',[]):
  if c.get('commentType')!='SUBCELLULAR LOCATION':continue
  for x in c.get('subcellularLocations',[]):
   q=x.get('location',{});term=q.get('value','');ev=evidence(q.get('evidences',[]));groups=classify(term)
   if groups:l.append({'term':term,'groups':groups,'type':'experimental' if any(v['code']=='ECO:0000269' for v in ev) else 'inferred','source':'UniProt cellular location','id':q.get('id',''),'evidence':ev,'isoform':c.get('molecule')})
 for x in a.get('uniProtKBCrossReferences',[]):
  if x['database']!='GO':continue
  prop={v['key']:v['value'] for v in x['properties']};t=prop.get('GoTerm','')
  if not t.startswith('C:'):continue
  groups=classify(t)
  if groups:
   code=prop.get('GoEvidenceType','');l.append({'term':t[2:],'groups':groups,'type':'experimental' if code.split(':')[0] in experimental else 'inferred','source':'Gene Ontology '+code,'id':x['id'],'evidence':evidence(x.get('evidences',[]))})
 return {'accession':a['primaryAccession'],'name':p,'annotations':l}
records={}
for i in range(0,len(allgenes),20):
 batch=allgenes[i:i+20];f=Path(f'up{i}.json')
 if not f.exists():
  q='organism_id:9606 AND reviewed:true AND ('+' OR '.join('gene_exact:'+alias.get(g,g) for g in batch if not g.endswith('-AS1'))+')'
  url='https://rest.uniprot.org/uniprotkb/search?'+urllib.parse.urlencode({'query':q,'format':'json','fields':'accession,gene_names,protein_name,cc_subcellular_location,go_c','size':100})
  f.write_bytes(urllib.request.urlopen(url,timeout=12).read())
 data=json.loads(f.read_text())
 for a in data['results']:
  names=[x.get('geneName',{}).get('value') for x in a.get('genes',[])]
  for g in batch:
   if alias.get(g,g) in names:
    if g not in records:records[g]=parse_item(a)
print('union',len(allgenes),'protein mapped',len(records),'unmapped',set(allgenes)-set(records))
out=[]
for g in allgenes:
 out.append({'symbol':g,'currentSymbol':alias.get(g,g),'common2017':None if g not in old else ('MAGMA gene-based' if old.index(g)<47 else 'SNP mapped only'),'rare2026':rare.get(g),'morph2023':morph.get(g),'ontology2023':syngo.get(g,[]),'protein':records.get(g),'noncoding':g.endswith('-AS1')})
data={'genes':out,'phenotypes':phen,'sourceDate':'2026-12-28','sources':{'common2017':'https://pmc.ncbi.nlm.nih.gov/articles/PMC5665562/','commonSupplement':'https://pmc-oa-opendata.s3.amazonaws.com/PMC5665562.1/NIHMS871043-supplement-1.docx','rare2026':'https://pmc.ncbi.nlm.nih.gov/articles/PMC13754570/#Tab2','morph2023':'https://pmc.ncbi.nlm.nih.gov/articles/PMC10345092/','morphSource':'https://pmc-oa-opendata.s3.amazonaws.com/PMC10345092.1/41467_2023_39946_MOESM4_ESM.xlsx','uniprot':'https://rest.uniprot.org/uniprotkb/search','associations2018':'https://elifesciences.org/articles/41714','go':'https://geneontology.org/docs/guide-go-evidence-codes/'}}
Path('atlas-data.json').write_text(json.dumps(data,separators=(',',':'),ensure_ascii=False))
