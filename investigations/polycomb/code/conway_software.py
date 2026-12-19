# investigations/polycomb/code/conway_software.py
"""Check publicly downloadable Linux Bowtie 1 builds compatible with the local Bowtie2 reference."""
import pathlib,os,json,sys
import requests,hashlib
from common import hash_file

dest=pathlib.Path(os.environ['PCWORK'])/'conway'
api='https://api.anaconda.org/package/bioconda/bowtie'
record=dest/'bowtie.json'
if not record.exists():
    x=requests.get(api,timeout=(20,120))
    print(x.url,x.status_code,flush=True)
    x.raise_for_status()
    record.write_bytes(x.content)
info=json.loads(record.read_text())
print(hash_file(record),info.get('latest_version'))
files=[f for f in info['files'] if f['basename'].startswith('linux-64/') and f['version'] in ['1.2.2','1.2.3','1.3.0','1.3.1']]
for f in files:
    print(f['basename'],f.get('size'),f.get('sha256'),f['attrs']['depends'])
