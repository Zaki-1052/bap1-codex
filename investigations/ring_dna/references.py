# investigations/ring_dna/references.py
"""Inventory published Dnmt3a perturbation evidence and the supplementary coordinate conventions."""
from common import *
import requests
import openpyxl
from xml.etree import ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
import re

HERE=Path(__file__).resolve().parent
TAB=HERE/'results'
DOWN=W/'downloads/ring_dna'
KEEP=W/'retained/ring_dna'
BASE='https://pmc-oa-opendata.s3.amazonaws.com/'


def get(url):
    with requests.Session() as client:
        client.mount('https://',HTTPAdapter(max_retries=Retry(total=4,backoff_factor=.8,status_forcelist=[429,500,502,503,504])))
        r=client.get(url,timeout=(15,120))
        r.raise_for_status()
        return r.content


def save(url,name,size=None):
    f=DOWN/name
    if not f.is_file():
        data=get(url)
        if size is not None:assert len(data)==size
        t=f.with_suffix(f.suffix+'.partial')
        t.write_bytes(data)
        t.replace(f)
    if size is not None:assert f.stat().st_size==size
    return dict(url=url,file=name,size=f.stat().st_size,sha256=hash_file(f))


def li():
    listing=ET.fromstring(get(BASE+'?list-type=2&prefix=PMC9170249.1/'))
    keys={q.find('{*}Key').text:int(q.find('{*}Size').text) for q in listing.findall('{*}Contents')}
    for i in [1,3,6,7,9,10]:
        key=next(k for k in keys if k.endswith(f'elife-66909-supp{i}.xlsx'))
        yield BASE+key,key.split('/')[-1],keys[key]


def series(key):
    url='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+key+'&targ=all&form=text&view=full'
    return url,key+'.soft',None


def inspect(item):
    url,name,size=item
    data=save(url,name,size)
    f=DOWN/name
    if name.endswith('.xlsx'):
        wb=openpyxl.load_workbook(f,read_only=True,data_only=True)
        for s in wb:
            print(name,s.title,s.max_row,s.max_column,list(s.iter_rows(max_row=2,max_col=9,values_only=True)),flush=True)
        wb.close()
    elif name.endswith('.soft'):
        text=f.read_text()
        assert '^SERIES = '+name.split('.')[0] in text
        counts=text.count('^SAMPLE = GSM')
        assert counts>0
        print(name,counts,'samples',re.findall('!Series_title = (.+)',text)[:2],flush=True)
    else:raise ValueError(name)
    return data


if __name__=='__main__':
    with ThreadPoolExecutor(3) as ex:
        jobs=[*li(),*[series(key) for key in ['GSE141587','GSE164265','GSE199885']]]
        records=list(ex.map(inspect,jobs))
    write(pd.DataFrame(records),TAB/'external_files.tsv')
