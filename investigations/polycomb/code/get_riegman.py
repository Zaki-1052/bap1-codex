# investigations/polycomb/code/get_riegman.py
"""Retrieve author-supplied contact calls for normal progenitors, separate from lab data."""
from pathlib import Path
from common import *
from xml.etree import ElementTree as ET
import requests
from zipfile import ZipFile
import re

PATH=Path(os.environ["PCWORK"])/"riegman"
TAB=Path(os.environ["PC"])/"results"
PATH.mkdir(exist_ok=True)
X="https://cdn.elifesciences.org/preprints/111003/elife-preprint-111003-v1.xml"
E="https://www.ebi.ac.uk/europepmc/webservices/rest/PPR898286/"
items=[]
def take(src,name):
    print(src,name)
    out=PATH/name
    if not out.exists():
        with requests.get(src,stream=True,timeout=(20,180)) as r:
            print('fetch',r.status_code,r.headers.get('content-type'))
            r.raise_for_status()
            temp=out.with_suffix('.partial')
            with temp.open('wb') as h:
                for b in r.iter_content(2**20):h.write(b)
            if name.endswith('.xml'):
                tree=ET.parse(temp)
                s=' '.join(tree.getroot().itertext())
                assert ("609103" in s or "10.7554/eLife.111003.1" in s) and 'Riegman' in s
            if name.endswith('.zip'):
                with ZipFile(temp) as z:assert z.testzip() is None
            temp.replace(out)
    items.append([src,name,out.stat().st_size,hash_file(out)])
    write(pd.DataFrame(items,columns=['url','retained_file','bytes','sha256']),TAB/'riegman_sources.tsv')
    print(items[-1])
    return out

def extracts(path):
    tree=ET.parse(path).getroot()
    body=tree.find('body')
    text='\n'.join([re.sub(r'\s+',' ',' '.join(d.itertext())) for d in body.iter() if d.tag in ['p','title','label']])
    (path.with_suffix('.txt')).write_text(text)
    for m in tree.iter('supplementary-material'):
        print(m.attrib,[e.get('{http://www.w3.org/1999/xlink}href') for e in m.iter('media')],''.join(m.itertext()).strip()[:80])

if __name__=='__main__':
    extracts(take(X,'reviewed.xml'))
    extracts(take(E+"fullTextXML","europepmc.xml"))
    data=take(E+'supplementaryFiles','supplement.zip')
    with ZipFile(data) as f:
        for item in f.filelist:print(item.filename,item.file_size)
