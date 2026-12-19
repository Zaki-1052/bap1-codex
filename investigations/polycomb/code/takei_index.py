# investigations/polycomb/code/takei_index.py
"""Inventory the published Takei adult cerebellum resources before choosing a biological comparison."""
from pathlib import Path
import json
import requests
import pandas as pd

from helpers import TAB, RET, hash_file, write

STUDY=RET/'takei'
STUDY.mkdir(exist_ok=True)
REPO='CaiGroup/dna-seqfish-plus-multi-omics'
COMMIT='a1c4c0c6ce1b100046daba8ca9bccf7a40eb3601'


def available(url,name):
    target=STUDY/name
    if target.exists():
        print('cached',name,target.stat().st_size,hash_file(target),flush=True)
    else:
        r=requests.get(url,timeout=(20,120))
        print(r.url,r.status_code,len(r.content),flush=True)
        r.raise_for_status()
        item=r.json()
        target.write_bytes(r.content)
        print(name,hash_file(target),flush=True)
    return json.loads(target.read_text())


def github():
    table=available(f'https://api.github.com/repos/{REPO}/git/trees/{COMMIT}?recursive=1','tree.json')
    assert table['truncated'] is False
    print('response sha',table['sha'],flush=True)
    d=pd.DataFrame([q for q in table['tree'] if q['type']=='blob'])
    assert d.path.is_unique
    print('files',len(d),'bytes',d['size'].sum(),flush=True)
    write(d,TAB/'takei_tree.tsv')
    for p in ['data/cerebellum','data/annotation','data/experimental-resources','scripts/downstream_analysis']:
        y=d[d.path.str.startswith(p)]
        print(p,len(y),'bytes',y['size'].sum())
        print(y[['path','size']].to_string(index=False),flush=True)


def zenodo():
    data=available('https://zenodo.org/api/records/7693825','record.json')
    print('zenodo',data['doi'],data['metadata']['title'])
    d=pd.DataFrame([dict(filename=f['key'],checksum=f['checksum'],size=f['size'],url=f['links']['self']) for f in data['files']])
    print(d.to_string(index=False))
    write(d,TAB/'takei_zenodo.tsv')


if __name__=='__main__':
    github()
    # The Zenodo archive API returned 403. No Zenodo object is needed for these processed profiles.
