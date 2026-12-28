import zipfile,xml.etree.ElementTree as E,re
ns={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main','r':'http://schemas.openxmlformats.org/officeDocument/2006/relationships'}
def sheets(p):
 z=zipfile.ZipFile(p); wb=E.fromstring(z.read('xl/workbook.xml'));ns={'s':wb.tag.split('}')[0][1:],'r':('http://purl.oclc.org/ooxml/officeDocument/relationships' if 'purl.oclc.org' in wb.tag else 'http://schemas.openxmlformats.org/officeDocument/2006/relationships')};rels=E.fromstring(z.read('xl/_rels/workbook.xml.rels'));link={x.get('Id'):x.get('Target') for x in rels};ss=[]
 if 'xl/sharedStrings.xml' in z.namelist():ss=[''.join(x.itertext()) for x in E.fromstring(z.read('xl/sharedStrings.xml'))]
 for s in wb.findall('.//s:sheet',ns):
  target=link[s.get('{'+ns['r']+'}id')];f=target.lstrip('/') if target.startswith('/') else 'xl/'+target
  if f not in z.namelist():continue
  w=E.fromstring(z.read(f));rows=[]
  for row in w.findall('.//s:row',ns):
   d={}
   for c in row.findall('s:c',ns):
    k=re.match('[A-Z]+',c.get('r')).group();v=c.findtext('s:v',None,ns)
    if v is not None:d[k]=ss[int(v)] if c.get('t')=='s' else v
    elif c.get('t')=='inlineStr':d[k]=''.join(c.itertext())
   if d:rows.append(d)
  yield s.get('name'),rows
