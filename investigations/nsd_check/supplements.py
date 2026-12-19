# investigations/nsd_check/supplements.py
"""Check open supplementary tables for published regional measurements."""
from pathlib import Path
import os
import hashlib
import requests
import io
import zipfile

out=Path(os.environ['WORK'])/'retained/nsd_check'
out.mkdir(exist_ok=True)
for number in [5,4]:
    name=f'mmc{number}.xlsx'
    for link in [f'https://ars.els-cdn.com/content/image/1-s2.0-S1097276523002459-{name}',
        f'https://pmc.ncbi.nlm.nih.gov/articles/instance/10230755/bin/NIHMS1895315-supplement-{number}.xlsx']:
        try:
            with requests.get(link,stream=True,timeout=(10,40)) as res:
                print(link,res.status_code,res.headers.get('Content-Type'),res.headers.get('Content-Length'))
                if not res.ok:continue
                buf=io.BytesIO()
                for chunk in res.iter_content(chunk_size=2**16):
                    buf.write(chunk)
                    if buf.tell()>15*2**20:
                        print("Size over 15 MiB, stopping")
                        break
                if not zipfile.is_zipfile(buf):
                    print('No xlsx found')
                    continue
                with zipfile.ZipFile(buf) as z:
                    assert 'xl/workbook.xml' in z.namelist()
                    print(z.read('xl/workbook.xml').decode()[:1200])
                content=buf.getvalue()
                print(name,len(content),hashlib.sha256(content).hexdigest())
                (out/name).write_bytes(content)
                break
        except requests.RequestException as e:
            print('Request failed',type(e).__name__,str(e)[:180])
