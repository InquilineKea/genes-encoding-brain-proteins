#!/usr/bin/env python3
"""Keep all original files, but route old Pages URLs to the new canonical atlas.
Only public HTML pages are changed; assets and verification records remain intact.
"""
from pathlib import Path
import re
from urllib.parse import quote
from html import escape
ROOT=Path(__file__).resolve().parents[1]
OLD="/genes-encoding-brain-proteins/"
NEW="https://inquilinekea.github.io/intelligence-neuronal-complexity-atlas/"
OLD_BASE="https://inquilinekea.github.io"+OLD
MARK="<!-- ATLAS-MOVED-V1 -->"
SCRIPT="""<!-- ATLAS-MOVED-V1 --><script>(function(){var old='/genes-encoding-brain-proteins/',path=location.pathname;if(location.hostname.toLowerCase()==='inquilinekea.github.io'){if(path===old.slice(0,-1))path=old;if(path.indexOf(old)===0){location.replace('https://inquilinekea.github.io/intelligence-neuronal-complexity-atlas/'+path.slice(old.length)+location.search+location.hash);}}})();</script>"""
changed=0
for p in sorted(ROOT.rglob("*.html")):
    rel=p.relative_to(ROOT)
    if any(x in {".git",".github","node_modules"} for x in rel.parts) or p.name.startswith("google") or p.name=="404.html":continue
    src=p.read_text(encoding="utf-8")
    if MARK in src:continue
    suffix="" if rel.as_posix()=="index.html" else quote(rel.as_posix(),safe="/")
    target=NEW+suffix
    # Existing canonical/OG/schema references are updated without touching assets or relative paths.
    t=src.replace(OLD_BASE,NEW)
    if 'rel="canonical"' not in t.lower() and "rel='canonical'" not in t.lower():
        t=re.sub(r"</head>",'<link rel="canonical" href="'+escape(target,quote=True)+'"></head>',t,count=1,flags=re.I)
    t,n=re.subn(r"<head\b[^>]*>",lambda m:m.group(0)+SCRIPT,t,count=1,flags=re.I)
    if n!=1:continue
    banner='<noscript><p>This atlas moved to <a href="'+escape(target,quote=True)+'">Genetics of Intelligence and Neuronal Complexity</a>. The original record remains available below.</p></noscript>'
    t=re.sub(r"<body\b[^>]*>",lambda m:m.group(0)+banner,t,count=1,flags=re.I)
    if rel.as_posix()=="index.html":
        t=t.replace("Human Cortical Neurons<br>&amp; Intelligence","Genetics of Intelligence<br>&amp; Neuronal Complexity")
    p.write_text(t,encoding="utf-8");changed+=1
assert MARK in (ROOT/"index.html").read_text()
assert MARK in (ROOT/"genes/grm3.html").read_text()
assert MARK in (ROOT/"records/cpx-1004.html").read_text()
print(f"Installed non-destructive deep-link redirects in {changed} original pages.")
