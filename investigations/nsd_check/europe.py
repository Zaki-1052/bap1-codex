# investigations/nsd_check/europe.py
"""Check alternate public supplementary file resource and PubMed record metadata."""
import requests
import zipfile
import io
import os
from pathlib import Path
import hashlib
base='https://www.ebi.ac.uk/europepmc/webservices/rest/'
link=base+'search'
for pid in [37098340,37952155]:
    res=requests.get(link, params={'query':f'EXT_ID:{pid} AND SRC:MED','format':'json'},timeout=20)
    print(res.url, res.status_code)
    if res.ok:
        for row in res.json()['resultList']['result']:
            print({key:row.get(key) for key in ['title','doi','pubType','hasSuppl','pmcid']})
link=base+'PMC10230755/supplementaryFiles'
with requests.get(link,stream=True,timeout=(10,40)) as res:
    print(link,res.status_code,res.headers.get('Content-Type'),res.headers.get('Content-Length'))
    if res.ok:
        buf=io.BytesIO()
        for chunk in res.iter_content(chunk_size=2**16):
            buf.write(chunk)
            if buf.tell()>30*2**20:
                print("Size over 30 MiB, stopping")
                break
        if zipfile.is_zipfile(buf):
            with zipfile.ZipFile(buf) as z:
                print(z.namelist())
                for n in [4,5]:
                    name=f'NIHMS1895315-supplement-{n}.xlsx'
                    if name in z.namelist():
                        b=z.read(name)
                        print(name, len(b), hashlib.sha256(b).hexdigest())
                        (Path(os.environ['WORK'])/'retained/nsd_check'/name).write_bytes(b)
        else:print(buf.getvalue()[:700])
