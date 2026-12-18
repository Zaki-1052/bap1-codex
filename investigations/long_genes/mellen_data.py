# investigations/long_genes/mellen_data.py
"""Retrieve only published granule cell tables and annotations from GSE95628 subseries."""
from common import *
import requests,gzip,time,re

TAB=Path(__file__).resolve().parent/'results'
BASE=W/'downloads/mellen'
BASE.mkdir(exist_ok=True)
SECTIONS=['GSE95599','GSE95583','GSE95600','GSE95622','GSE95627']


def get(name,url):
    p=BASE/name
    if not p.exists():
        r=requests.get(url,timeout=(20,100))
        r.raise_for_status()
        if name.endswith('.gz'):
            assert r.content[:2]==b'\x1f\x8b'
            assert len(gzip.decompress(r.content))>100
        elif name.endswith('.soft'):assert r.text.startswith('^SERIES')
        p.write_bytes(r.content)
        time.sleep(.5)
    return p


def main():
    files=[]
    methods=[]
    for key in SECTIONS:
        query=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={key}&targ=all&form=text&view=full'
        info=get(key+'.soft',query)
        files.append(dict(series=key,file=info.name,url=query,size=info.stat().st_size,sha256=hash_file(info)))
        source=info.read_text()
        assert '28847947' in source and 'GSE95628' in source
        subject=key
        for line in source.splitlines():
            if line.startswith('^SAMPLE = '):subject=line.split(' = ',1)[1]
            if line.startswith(('!Series_summary','!Series_overall_design','!Series_title','!Sample_title',
                 '!Sample_source_name','!Sample_characteristics','!Sample_data_processing','!Sample_description','!Sample_library_strategy')):
                field,value=line.split(' = ',1)
                methods.append(dict(series=key,unit=subject,field=field,text=value))
            if not line.startswith('!Series_supplementary_file'):continue
            uri=line.split(' = ')[1].replace('ftp://','https://')
            assert uri.startswith(f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE95nnn/{key}/suppl/{key}_')
            name=uri.split('/')[-1]
            if not name.endswith('.txt.gz'):continue
            f=get(name,uri)
            with gzip.open(f,'rt') as h:
                start=h.readline().strip()
                ex=h.readline().strip()
            print(name,f.stat().st_size,start[:290],ex[:230],flush=True)
            files.append(dict(series=key,file=f.name,url=uri,size=f.stat().st_size,sha256=hash_file(f)))
    write(pd.DataFrame(files),TAB/'mellen_files.tsv')
    write(pd.DataFrame(methods),TAB/'mellen_notes.tsv')
if __name__=='__main__':main()
