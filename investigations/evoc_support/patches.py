# investigations/evoc_support/patches.py
"""Identify ordinary mm10 chromosome coordinates represented by fix and alternate alignments."""
from common import *
import requests,gzip,re,json
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

HERE=Path(__file__).resolve().parent
TAB=HERE/'results'
RAW=W/'downloads/evoc_support'
KEEP=W/'retained/evoc_support'
URL='https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/'
TABLES=['fixSeqLiftOverPsl','altSeqLiftOverPsl','altSeqLiftOverPslStrains1','genomicSuperDups']
CATEGORIES=['fix','alternate','strain','duplication']


def download():
    RAW.mkdir(exist_ok=True)
    s=requests.Session()
    s.mount('https://',HTTPAdapter(max_retries=Retry(total=4,backoff_factor=.8,status_forcelist=[429,500,502,503,504])))
    rows=[]
    for name in TABLES:
        for suffix in ['.sql','.txt.gz']:
            n=name+suffix
            p=RAW/n
            if not p.exists():
                v=s.get(URL+n,timeout=(30,120))
                v.raise_for_status()
                if suffix.endswith('gz'):gzip.decompress(v.content)
                p.write_bytes(v.content)
            rows.append(dict(url=URL+n,name=n,bytes=p.stat().st_size,sha256=hash_file(p)))
    write(pd.DataFrame(rows),TAB/'source_files.tsv')
    print(pd.DataFrame(rows).to_string(index=False))


if __name__=='__main__':download()
