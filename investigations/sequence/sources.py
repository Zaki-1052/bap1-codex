# investigations/sequence/sources.py
"""Retrieve published source tables named by primary articles in the public PMC archive."""
from common import *
import requests,zipfile,io
from xml.etree import ElementTree as ET
from urllib.parse import urljoin
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

HERE=Path(__file__).resolve().parent
TAB=HERE/'results'
SRC=W/'downloads/sequence'
REF=W/'downloads/literature'
KEEP=W/'retained/sequence'
ARTICLES=['PMC13659243','PMC9451156','PMC8786823','PMC7797059','PMC7364778','PMC9530848']


def papers():
    with requests.Session() as session:
        session.mount('https://',HTTPAdapter(max_retries=Retry(total=4,backoff_factor=.5,status_forcelist=[429,500,502,503,504])))
        for article in ARTICLES:
            xml=REF/(article+'.xml')
            if not xml.exists():
                print('check separately, no XML',article,flush=True)
                continue
            link=(REF/(article+'.source')).read_text().strip()
            assert link.startswith('https://pmc-oa-opendata.s3.amazonaws.com/')
            root=ET.parse(xml)
            urls=sorted({t.get('{http://www.w3.org/1999/xlink}href') for t in root.iter()
                     if t.tag in ['media','supplementary-material'] and t.get('{http://www.w3.org/1999/xlink}href')})
            for name in urls:
                assert Path(name).name==name and not name.startswith('.')
                url=urljoin(link,name)
                path=SRC/(article+'_'+name)
                if not path.exists():
                    response=session.get(url,timeout=(15,120))
                    response.raise_for_status()
                    path.write_bytes(response.content)
                member=[]
                if name.endswith(('.zip','.xlsx')):
                    with zipfile.ZipFile(path) as z:
                        assert not z.testzip()
                        if name.endswith('.zip'):
                            member=[(f.filename,f.file_size) for f in z.infolist()]
                elif name.endswith('.pdf'):assert path.read_bytes().startswith(b'%PDF')
                else:raise ValueError(name)
                print(article,path.name,path.stat().st_size,member[:20],flush=True)
                yield dict(article=article,xml_sha256=hash_file(xml),url=url,name=path.name,bytes=path.stat().st_size,
                           sha256=hash_file(path),contents=str(member))


if __name__=='__main__':
    SRC.mkdir(exist_ok=True)
    records=list(papers())
    write(pd.DataFrame(records),TAB/'public_tables.tsv')
