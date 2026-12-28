"""Validate crawlability and content of every generated canonical record locally, no live Google queries."""
import json,html.parser,urllib.parse as u,xml.etree.ElementTree as E
from pathlib import Path
m=json.load(open('search-record-manifest.json'));base=m['base']
class Parse(html.parser.HTMLParser):
 def __init__(self):super().__init__();self.canon=[];self.robots=[];self.href=[];self.title=0;self.h1=0;self.desc=[];self.ld=[];self.inld=False
 def handle_starttag(self,tag,attrs):
  a=dict(attrs)
  if tag=='link' and a.get('rel')=='canonical':self.canon.append(a.get('href'))
  if tag=='meta' and a.get('name')=='robots':self.robots.append(a.get('content'))
  if tag=='meta' and a.get('name')=='description':self.desc.append(a.get('content'))
  if tag=='a' and a.get('href'):self.href.append(a['href'])
  if tag=='title':self.title+=1
  if tag=='h1':self.h1+=1
  if tag=='script' and a.get('type')=='application/ld+json':self.inld=True
 def handle_endtag(self,tag):
  if tag=='script':self.inld=False
 def handle_data(self,d):
  if self.inld:self.ld.append(json.loads(d))
def parse(path):
 f=Path(path or 'index.html');assert f.exists(),str(f);p=Parse();p.feed(f.read_text());return f,p
urls=[x.text for x in E.parse('sitemap.xml').findall('.//{*}loc')];assert len(urls)==len(set(urls))==len(m['indexableUrls']);assert all(h.startswith(base) for h in urls)
for path in m['indexableUrls']:
 f,p=parse(path);assert p.canon==[base+path],(path,p.canon);assert len(p.desc)==1 and p.title==1 and p.h1>=1,(path,p.title,p.h1);assert len(p.ld)>=1;assert len(p.robots)==1 and p.robots[0].startswith('index,follow'),path
 # local record links in the same site resolve to actual files
 for h in p.href:
  dst=u.urljoin(base+path,h)
  if not dst.startswith(base):continue
  local=u.urlparse(dst).path.removeprefix(u.urlparse(base).path)
  if local in ('','index.html'):continue
  assert Path(u.unquote(local)).is_file(),(path,h,local)
for g,z in m['geneRecords'].items():
 f,p=parse(z['path'])
 assert p.canon==[base+z['path']],g
 if not z['indexable']:assert p.robots==['noindex,follow'] and base+z['path'] not in urls,g
 else:assert base+z['path'] in urls
# Static gene and complex directories link to all actual files without script.
_,pg=parse('gene-records.html');_,pc=parse('complex-records.html')
assert all(z['path'] in pg.href for z in m['geneRecords'].values());assert all(z['path'] in pc.href for z in m['complexRecords'].values())
k=Path(m['geneRecords']['KDM5B']['path']).read_text();assert 'Barnes maze' in k and '37231097' in k and 'Gene structure' in k
c=Path(m['complexRecords']['CPX-285']['path']).read_text();assert 'GluN1' in c and 'Q05586' in c and '7EU8' in c
print('Validated',len(urls),'unique sitemap canonicals,',len(m['geneRecords']),'static genes,',len(m['complexRecords']),'static complexes, local links and source-specific content.')
