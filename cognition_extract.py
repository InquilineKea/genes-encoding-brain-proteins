"""Extract factual published results only; no participant-level data or embedded workbook metadata."""
import argparse,json,csv,math,re,hashlib,gzip,collections
from pathlib import Path
import xml.etree.ElementTree as E
from cognition_xlsx import sheets
p=argparse.ArgumentParser();p.add_argument('--source-dir',required=True);p.add_argument('--output-dir',default='.');a=p.parse_args()
D=Path(a.source_dir);O=Path(a.output_dir)
def txt(t):return ''.join(t.itertext()).replace('\n',' ').strip()
def num(x):
 if x is None:return None
 x=x.strip().replace('−','-').replace('–','-').replace('×','x').replace(' ','').replace('\u2009','')
 x=x.replace('x10','e')
 try:return float(x)
 except:return None
def integer(x):v=num(x);return int(v) if v is not None else None
def tbl(id,i):
 t=E.parse(D/(id+'.xml')).getroot().findall('.//table-wrap')
 for x in t:
  if txt(x.find('label')).split()[-1]==str(i):return [[txt(c) for c in row] for row in x.findall('.//tr')]
 raise ValueError((id,i))
studies=[
 {'id':'math','title':'Zhang et al. · Mathematical abilities in Chinese children','year':2023,'ancestry':'Chinese children · Shaanxi / Gansu','n':1146,'domain':'child','phenotype':'11 directly administered Heidelberg mathematics subtests','method':'Genome-wide additive SNP tests plus MAGMA','doi':'10.1111/gbb.12843','pmc':'PMC10067424','note':'Seven correlated variants (r² > 0.8) at one mathematical-reasoning locus, not seven independent loci. Nearest gene CSMD3 does not establish causality. Eleven outcomes; nominal genome-wide threshold is not a cross-trait multiplicity guarantee.'},
 {'id':'read','title':'Wang et al. · Chinese word reading fluency','year':2022,'ancestry':'Chinese children · four recruitment districts','n':2284,'domain':'child','phenotype':'Eight direct reading, language and rapid-naming measures','method':'Genome-wide SNP and MAGMA tests','doi':'10.1111/gbb.12833','pmc':'PMC9994172','note':'Directly genotyped rs6446395 in EVC; published G-allele direction is kept, but article inconsistently calls G major and minor. PRDM10 is gene-based; no causal allele inferred.'},
 {'id':'hk','title':'Chung et al. · Hong Kong bilingual children','year':2024,'ancestry':'Hong Kong Chinese children (ages 5–12)','n':1046,'domain':'child','phenotype':'34 directly administered Chinese/English language and literacy tasks','method':'SNP tests, MAGMA, GTEx v7 expression-prediction models','doi':'10.1038/s41539-024-00229-7','pmc':'PMC10973362','note':'Five author-filtered phenotype–locus records at four unique lead SNPs. Only two survive the reported FDR<0.05. MAGMA and imputed-expression tests are separate evidence layers; not independent replications, not causal expression.'},
 {'id':'japan','title':'Shinoda et al. · Tohoku Medical Megabank','year':2025,'ancestry':'Japanese elderly community cohort','n':2571,'domain':'aging','phenotype':'Continuous Japanese MMSE; binary low cognitive performance also tested','method':'FastGWA continuous; FastGWA-GLMM binary','doi':'10.1111/gbb.70038','pmc':'PMC12535208','note':'Two intergenic signals in continuous MMSE, none in binary MMSE. Both rare alternate alleles; associations preliminary and not direct general intelligence. Excluding educational attainment covariate did not materially change results.'},
 {'id':'moca','title':'East Asian MoCA association within AD study','year':2026,'ancestry':'East Asian cohort including clinical diagnostic groups','n':4346,'domain':'clinical','phenotype':'Montreal Cognitive Assessment (MoCA)','method':'Genome-wide SNP and gene-level tests','doi':'10.1002/alz.71219','pmc':'PMC12910251','note':'FAM135A-region and APOE-region associations in disease-related setting, not population-general intelligence. FAM135A is a nearby locus, not causal proof.'},
 {'id':'zhejiang','title':'Zhejiang cognitive impairment WGS','year':2026,'ancestry':'Chinese matched case/control cohort','n':1040,'domain':'clinical','phenotype':'Cognitive impairment case-control','method':'GWAS, suggestive P<1e-5; follow-up AD-related datasets','doi':'10.1007/s00439-026-02887-6','pmc':'PMC13675299','note':'15 suggestive loci; none reach P<5e-8 in discovery. Follow-up AD-proxy/AD outcome is not the same phenotype; nearby variants can have low LD. No conversion from odds ratio to cognitive-score effects.'},
 {'id':'taiwan','title':'Taiwan Biobank targeted cognitive-aging study','year':2021,'ancestry':'Older Taiwanese participants','n':25195,'domain':'aging','phenotype':'MMSE score','method':'Targeted dopamine-related loci, 791 SNPs; dominant/recessive models','doi':'10.18632/aging.203321','pmc':'PMC8351692','note':'Not genome-wide discovery. Six variants survive the paper’s 791-SNP correction in one model; recessive effects of rare alleles can have very few homozygotes.'},
 {'id':'twins','title':'Chinese adult dizygotic twin GWAS','year':2017,'ancestry':'Chinese middle and older-age DZ twins','n':278,'domain':'aging','phenotype':'MoCA cognitive function','method':'Genome-wide kinship model; gene-based VEGAS2','url':'https://pubmed.ncbi.nlm.nih.gov/28808816/','note':'139 twin pairs; zero genome-wide significant SNPs. Thirteen suggestive variants; source abstract lacks exact full locus table. Do not interpret zero hits as absence of genetic effects.'},
 {'id':'choice','title':'CHOICE cohort WGS conference abstract','year':2026,'ancestry':'Community-dwelling Chinese adults ≥60','n':10306,'domain':'clinical','phenotype':'MMSE <24 cognitive impairment (2,981 cases / 7,325 controls)','method':'WGS GWAS, conference abstract','doi':'10.1002/alz71965_004474','pmc':'PMC13837458','note':'Authors report signals near AUTS2, CTNND1 and OLFM4; abstract does not give exact lead SNPs, p-values or effect sizes. Held as abstract-only, not validated locus records.'}
]
for x in studies:
 if 'url' not in x:x['url']='https://doi.org/'+x['doi']
variants=[];tests=[];mention=[]
def add(st,phen,v,genes,p,**k):
 rec={'study':st,'phenotype':phen,'snp':v,'genes':genes,'p':p,**k};variants.append(rec)
def gtest(st,phen,g,p,**k):tests.append({'study':st,'phenotype':phen,'gene':g,'p':p,**k})
for i,r in enumerate(tbl('PMC10067424',1)[1:]):
 chr,pos=r[2].split(':');add('math','Mathematical reasoning',r[1],['CSMD3'],num(r[-1]),kind='GW SNP · linked',tier='gws',chr=chr,pos=int(pos),build='GRCh37/hg19 (reported)',beta=num(r[7]),se=num(r[8]),maf=num(r[4]),freq=num(r[5]),info=num(r[6]),effect=None,other=None,locus='math:CSMD3',lead=i==0,relation='Nearest gene; intergenic',source='Table 1',note='Seven LD-linked records; effect allele not identified in table.')
for g,phen,z,p in [('LINGO2','Subtraction',4.60,2.08e-6),('OAS1','Spatial conception',4.62,1.90e-6),('HECTD1','Division',4.54,2.80e-6)]:gtest('math',phen,g,p,method='MAGMA',threshold=2.82e-6,z=z,source='Results (gene-based MAGMA)',tier='gene')
add('math','Division','rs133885',[],1.053e-5,kind='Targeted replication',tier='targeted',effect=None,source='Results',note='One of 585 previous SNPs; P below 0.05/585; source says allele direction concordant, no harmonized allele provided here.')
add('read','Word reading fluency','rs6446395',['EVC'],7.33e-10,kind='GW SNP',tier='gws',chr='4',pos=None,build=None,beta=-.120,se=.020,units='Standardized beta',maf=.442,effect='G',other='A',locus='read:EVC',lead=True,relation='Intragenic; not proven coding effect',source='Results / Fig. 1–3',note='Article is inconsistent when describing G as major versus minor allele; effect sign and standardized coefficient transcribed as reported.')
gtest('read','Word reading fluency','PRDM10',2.47e-6,method='MAGMA',threshold=2.91e-6,z=4.57,source='Results / Table S3',tier='gene')
# Table 10 maps test labels. Supplemental Data 3 retains beta and SE for the matched primary rows.
ph={x[0]:x[1] for x in tbl('PMC10973362',10)[1:]};S={n:r for n,r in sheets(D/'HK-snp.xlsx')}
supp=S['T1.SNP-based significant'][2:];source_primary=tbl('PMC10973362',1)[1:]
core={(r[0],r[3]):r for r in source_primary}
for x in supp:
 if not x.get('E','').startswith('rs') or num(x.get('J')) is None:continue
 k=(x['B'],x['E']);main=core.get(k);g=[main[10].split('(')[0]] if main else []
 add('hk',ph.get(x['B'],x['A']),x['E'],g,num(x['J']),kind='Author-filtered LD-clumped SNP' if main else 'Supplementary GW-threshold SNP',tier='gws' if main else 'supplement',chr=x['C'],pos=integer(x['D']),build='Source-reported coordinates; build not independently confirmed',beta=num(x['H']),se=num(x['I']),effect=x['G'],other=x['F'],maf=num(x['K']),info=num(x['M']),q=num(x['O']),locus='hk:'+x['E'],lead=bool(main),relation='Nearest gene from primary Table 1' if main else 'Supplementary variants not promoted to primary nearest-gene roster',source='Supplementary Data 3.1 / Table 1',note=('Table 1 supported by correlated variants, MAF/R² criteria; reported FDR displayed.' if main else 'Not one of five author-filtered primary phenotype–locus records.'))
assert len([v for v in variants if v['study']=='hk' and v['tier']=='gws'])==5
for n,r in sheets(D/'HK-magma.xlsx'):
 for x in r[2:]:
  if num(x.get('M')) is None or num(x['M'])>=.05:continue
  gtest('hk',ph.get(x['A'],x['A']),x['B'],num(x['L']),method='MAGMA',q=num(x['M']),z=num(x['K']),entrez=x['D'],source='Supplementary Data 6.1',tier='gene')
for n,r in sheets(D/'HK-twas.xlsx'):
 for x in r[2:]:
  if num(x.get('S')) is None or num(x['S'])>=.05:continue
  gtest('hk',ph.get(x['A'],x['A']),x['C'],num(x['D']),method='S-MultiXcan',q=num(x['S']),ensembl=x['B'].split('.')[0],tissue=x.get('H'),bestSingleTissueP=num(x.get('G')),source='Supplementary Data 5.1 (GTEx v7 weights)',tier='twas',note='Predicted expression association; model reference differs from cohort. Not measured expression or proven target.')
for r in tbl('PMC10973362',2)[1:]:
 if num(r[5]) is not None and num(r[5])<.05:gtest('hk',ph.get(r[0],r[0]),r[2],num(r[4]),q=num(r[5]),tissue=r[1],z=num(r[3]),method='S-PrediXcan',tier='twas',source='Table 2',note='Prediction-model evidence, not measured expression.')
for r in tbl('PMC12535208',3)[1:]:
 g=re.findall(r'(\w+)\s*\(distance',r[7]);add('japan','Continuous MMSE',r[0],g,num(r[8]),kind='GW SNP',tier='gws',chr=r[1].split('p')[0],pos=integer(r[2]),build='Source coordinates; build not harmonized',ref=r[3],alt=r[4],freq=num(r[5]),beta=num(r[9]),se=num(r[10]),locus='japan:'+r[0],lead=True,relation='Intergenic neighboring genes',source='Table 3',note='Reported effect coding not harmonized; alternate allele frequency shown.')
gtest('japan','Continuous MMSE','SNX5',None,method='Chromatin-interaction mapping',tier='mapped',source='Results / Table S2',note='Candidate gene assigned by FUMA, not a significant gene test.')
for g,t in [('BFSP1','Tibial nerve'),('RN7SKP74','Sun-exposed skin'),('LINC00652','Adrenal gland')]:gtest('japan','Continuous MMSE',g,None,method='GTEx v8 eQTL mapping',tissue=t,tier='mapped',source='Results / Table S2',note='Not brain evidence; mapping, not independent cognitive association.')
add('moca','MoCA across diagnostic groups','rs150786294',['FAM135A'],3.4e-8,kind='GW SNP',tier='gws',effect='C',beta=.267,locus='moca:FAM135A',lead=True,relation='Nearby locus',source='Results / Fig. 5',note='AD-related cohort; C allele frequency approximately 5.6% in gnomAD EAS as reported; coefficient scale not harmonized.')
gtest('moca','MoCA across diagnostic groups','APOE',None,method='Reported significant locus / gene test',tier='mapped',source='Results / Fig. 5A,C',note='Exact test statistic not transcribed; no invented p-value.')
zj=tbl('PMC13675299',1)[1:];zr=tbl('PMC13675299',2)[1:]
for r,q in zip(zj,zr):
 assert r[0]==q[0] and r[1]==q[1].replace('GPR39','GPR39')
 ch,pos=r[2].split(':');add('zhejiang','Cognitive impairment case/control',r[3],[r[1]],num(r[7]),kind='Suggestive GWAS SNP',tier='suggestive',chr=ch,pos=int(pos),build='GRCh37',effect=r[4],freq=num(r[5]),oddsRatio=num(r[6]),locus='zhejiang:'+r[0],lead=True,relation='Nearest gene',source='Tables 1–2',followup={'variant':q[2],'ldR2':num(q[3]),'distanceKb':num(q[4]),'metaP':num(q[15])},note='AD and AD-proxy meta-analysis is not replication of same phenotype; follow-up variant may be weakly linked.')
for r in tbl('PMC8351692',2)[2:]:
 # multirow model columns have blank separator. Select published corrected model only.
 for kind,bi,si,pi in [('Dominant',7,8,9),('Recessive',11,12,13)]:
  if len(r)<=pi or num(r[pi]) is None or num(r[pi])>=.05/791:continue
  add('taiwan','MMSE score',r[2],[r[1]],num(r[pi]),kind='Targeted '+kind.lower()+' model',tier='targeted',chr=r[0],effect=r[3],other=r[4],maf=num(r[6]),beta=num(r[bi]),se=num(r[si]),relation='Intragenic '+r[5],source='Table 2',note='Bonferroni threshold 0.05/791; not genome-wide. A1 minor allele; reported genetic model.')
for g in ['AUTS2','CTNND1','OLFM4']:gtest('choice','MMSE-defined impairment',g,None,method='Conference abstract locus mention',tier='abstract',source='Abstract',note='Lead variant and statistical details unavailable; held as unverified exact association.')
for g,p in [('TNRC18P1',1e-6),('FGFR1OP2',6e-6),('AKR1D1',2.3e-5)]:gtest('twins','MoCA',g,p,method='Exploratory VEGAS2',tier='suggestive',source='Abstract',note='No SNP met genome-wide threshold; abstract does not establish global gene-level multiplicity.')
assert len([v for v in variants if v['study']=='taiwan'])==6
# Pan-UKB source coverage only; all 5 EAS pairs failed trait heritability-Z QC. No positive loci implied.
pan=[]
for r in csv.DictReader(gzip.open(D/'panukb-manifest.bgz','rt'),delimiter='\t'):
 if r['trait_type']=='continuous' and r['pheno_sex']=='both_sexes' and r['phenocode'] in {'20016','20018','20023','399','4282'}:
  pan.append({'field':r['phenocode'],'description':r['description'],'modifier':r['modifier'],'nEAS':integer(r['n_cases_EAS']),'nEUR':integer(r['n_cases_EUR']),'qcEAS':r['phenotype_qc_EAS'],'qcEUR':r['phenotype_qc_EUR'],'pops':r['pops']})
assert len(pan)==5 and all(x['qcEAS']=='h2_z_insignificant' for x in pan)
# Expanded 2018 measured general-cognitive-function association catalogue, European discovery.
large=[]
for x in list(sheets(D/'Davies-genes.xlsx'))[0][1][2:]:
 large.append({'gene':x['A'],'chr':x['B'],'start':integer(x['C']),'end':integer(x['D']),'snps':integer(x['E']),'p':num(x['F'])})
assert len(large)==709 and len({x['gene'] for x in large})==708
ind=[]
for x in list(sheets(D/'Davies-locus.xlsx'))[0][1][2:]:
 if x.get('C')==x.get('D') and x.get('C'):
  ind.append({'chr':x['A'],'locus':x['B'],'snp':x['D'],'pos':integer(x['G']),'effect':x['E'],'other':x['F'],'maf':num(x['H']),'p':num(x['I']),'z':num(x['J']),'nearest':x.get('L',''),'distance':num(x.get('M')),'annotation':x.get('N',''),'cadd':num(x.get('O')),'rdb':x.get('P'),'eqtl':x.get('R')})
assert len(ind)==434 and len({x['locus'] for x in ind})==148
files=['HK-snp.xlsx','HK-magma.xlsx','HK-twas.xlsx','Davies-genes.xlsx','Davies-locus.xlsx','panukb-manifest.bgz']
data={'schema':'cognition-study-v1','sourceDate':'2026-12-28','studies':studies,'variants':variants,'geneTests':tests,'panUK':pan,'davies':{'n':300486,'url':'https://doi.org/10.1038/s41467-018-04362-x','genes':large,'variants':ind},'hashes':{f:hashlib.sha256((D/f).read_bytes()).hexdigest() for f in files}}
(O/'cognition-data.json').write_text(json.dumps(data,separators=(',',':'),ensure_ascii=False))
print('Cohort counts',collections.Counter(x['study'] for x in variants),collections.Counter(x['method'] for x in tests))
core=sorted({g for x in variants if x['tier']=='gws' for g in x['genes']}|{x['gene'] for x in tests if x['tier']=='gene'})
extended=sorted({g for x in variants for g in x['genes']}|{x['gene'] for x in tests})
(O/'eas-core-genes.json').write_text(json.dumps({'core':core,'extended':extended,'global':sorted(x['gene'] for x in large)},separators=(',',':')))
print('Core EAS',len(core),core,'Extended EAS',len(extended),'global',len(large))
