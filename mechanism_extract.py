"""Evidence lanes for measured cognitive phenotypes; no personal or group prediction.
Chen 2023 Table 1 is parsed from primary public PMC XML. EDU excluded from direct cognition lane."""
import json,hashlib,xml.etree.ElementTree as ET,re,sys,math,collections
from pathlib import Path
D=json.load(open('data.json'));C=json.load(open('cognition-data.json'));P=json.load(open('pathway-data.json'));M=json.load(open('comparison-data.json'));U=json.load(open('primary-mechanisms.json'))
cx=json.load(open('complex-summary-data.json'))['genes'] if Path('complex-summary-data.json').exists() else {}
src=Path(sys.argv[1]);root=ET.parse(src).getroot();t=next(x for x in root.findall('.//table-wrap') if ''.join(x.find('label').itertext())=='Table 1')
def txt(x):return ' '.join(''.join(x.itertext()).split())
def pval(s):
 s=s.replace('−','-').replace(' ','').replace('×10','e')
 try:return float(s)
 except ValueError:return None
def beta(s):
 if s=='NA':return None
 q=s.replace('−','-');nums=re.findall(r'-?\d+(?:\.\d+)?',q)
 return [float(n) for n in nums] if len(nums)==3 else None
chen={}
for tr in t.findall('.//tr')[2:]:
 r=[txt(c) for c in tr]
 if len(r)<12 or not r[0]:continue
 rec={}
 for k,i,n in [('RT',5,15798),('VNR',8,11905)]:
  pv=pval(r[i+1]);b=beta(r[i]);rec[k]={'p':pv,'betaSD':b[0] if b else None,'ci95':b[1:] if b else None,'carriers':int(r[i+2]),'phenotypeThreshold':.05/n,'phenotypeSignificant':pv is not None and pv<.05/n,'allTestSignificant':pv is not None and pv<.05/43485}
 chen[r[0]]=rec
assert len(chen)==8
orig={g['symbol']:g for g in D['genes']};dav=collections.defaultdict(list)
for g in C['davies']['genes']:dav[g['gene']].append(g)
studies={s['id']:s for s in C['studies']};easGene=collections.defaultdict(list);easLocus=collections.defaultdict(list);easOther=collections.defaultdict(list)
for t in C['geneTests']:
 st=studies[t['study']];r={'study':t['study'],'phenotype':t['phenotype'],'p':t['p'],'method':t.get('method'),'tier':t.get('tier')}
 if t.get('tier')=='gene' and st['domain']=='child':easGene[t['gene']].append(r)
 else:easOther[t['gene']].append(r)
for t in C['variants']:
 for g in t['genes']:
  easLocus[g].append({'study':t['study'],'domain':studies[t['study']]['domain'],'phenotype':t['phenotype'],'p':t['p'],'snp':t['snp'],'tier':t.get('tier'),'relation':t.get('relation')})
out={}
for g,z in M['genes'].items():
 o=orig.get(g,{});p=o.get('rare2026');common=o.get('common2017');cr=chen.get(g,{})
 directRare=bool(p and p['observedSignificant']) or any(x['phenotypeSignificant'] for x in cr.values())
 commonGene=common=='MAGMA gene-based' or bool(dav[g])
 combined=bool(p and not p['observedSignificant'])
 m=o.get('morph2023') or {};patchI=any('Intelligence' in x['set'] for x in m.values())
 u=U.get(g);neural=bool(u and u.get('neuralPerturbation'));behavior=bool(u and u.get('behavior'))
 clinical=bool(u and u.get('clinical')) or bool(p and p.get('prior','').startswith('DDG2P'))
 exp=P['genes'].get(g,{}).get('go',[]);experimental=[x for x in exp if x.get('experimental')]
 # Tier logic: direct gene-specific rare perturbation is a distinct bridge from statistical common gene mapping.
 if directRare and u and u.get('humanDose') and neural and behavior:tier='A0'
 elif directRare and neural and behavior:tier='A1'
 elif commonGene and patchI and neural and behavior:tier='A2'
 elif directRare and u and (neural or u.get('biochemical') and clinical):tier='B1'
 elif commonGene and patchI and neural:tier='B2'
 elif (combined or patchI or commonGene) and neural:tier='B3'
 elif directRare:tier='C1'
 elif commonGene and patchI:tier='C2'
 elif commonGene or combined:tier='D1'
 elif patchI or easGene[g] or any(x['domain']=='child' and x['tier']=='gws' for x in easLocus[g]) or common=='SNP mapped only':tier='D2'
 else:tier='E'
 lanes={'rareDirect':directRare,'rareCombined':combined,'commonGene':commonGene,'patchIntelligence':patchI,'patchOther':bool(m) and not patchI,'neuralPerturbation':neural if u else None,'animalBehavior':behavior if u else None,'clinical':clinical,'domainGene':bool(easGene[g]),'functionalGO':bool(experimental),'regulatory':z['coverage']['regulation']}
 # keep detailed evidence records distinct, never compute predicted cognitive impact or probability.
 out[g]={'name':z['name'],'accession':z['accession'],'tier':tier,'lanes':lanes,'common2017':common,'davies':dav[g],'rare2026':p,'chen2023':cr,'patch':m,'easGene':easGene[g],'easLocus':easLocus[g],'easOther':easOther[g],'experimentalGO':[{'term':x['term'],'id':x['id'],'code':x['code'],'pmids':x['pubmed']} for x in experimental],'pathways':z['details'].get('modules',[]),'context':{k:z['metrics'].get(k) for k in ['canonicalExons','halfLife','srsf1Sig','brainE','brainS','mouseIdentity','adultRpkm']},'mechanism':u,'assemblies':{k:cx.get(g,{}).get(k) for k in ['complexCount','physicalCount','maxDistinct','maxKnownCopies','coMembers','structures','matchedExactCount','maxPdbProteinChains','exactPdbCount','homologExampleCount','maxKnownMassKda','domainCount']}}
meta={'schema':'cognition-mechanistic-evidence-v1','chenSource':'https://pmc-oa-opendata.s3.amazonaws.com/PMC10260403.1/PMC10260403.1.xml','chenSha256':hashlib.sha256(src.read_bytes()).hexdigest(),'sources':{'rare2026':'https://pmc.ncbi.nlm.nih.gov/articles/PMC13754570/','chen2023':'https://doi.org/10.1038/s41588-023-01398-8','patch2023':'https://pmc.ncbi.nlm.nih.gov/articles/PMC10345092/','common2017':D['sources']['common2017'],'davies2018':C['davies']['url'],'eas':'cognition.html','go':'https://geneontology.org/docs/guide-go-evidence-codes/'},'counts':dict(collections.Counter(r['tier'] for r in out.values())),'curated':len(U),'directRare':sum(z['lanes']['rareDirect'] for z in out.values()),'geneCommon':sum(z['lanes']['commonGene'] for z in out.values()),'patchIntelligence':sum(z['lanes']['patchIntelligence'] for z in out.values()),'sourceHashes':{f:hashlib.sha256(Path(f).read_bytes()).hexdigest() for f in ['data.json','cognition-data.json','pathway-data.json','comparison-data.json','primary-mechanisms.json']+(['complex-summary-data.json'] if Path('complex-summary-data.json').exists() else [])}}
Path('mechanism-data.json').write_text(json.dumps({'meta':meta,'genes':out},ensure_ascii=False,separators=(',',':')))
print(meta['counts'],'direct rare',meta['directRare'],'common direct',meta['geneCommon'],'patchI',meta['patchIntelligence'])
print([(g,r['tier']) for g,r in out.items() if r['tier'].startswith(('A','B','C1'))])
