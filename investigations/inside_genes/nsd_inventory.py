# investigations/inside_genes/nsd_inventory.py
"""What supplies independent tests of NSD1-sensitive CG and DNMT3A targeting in cortex?"""
from common import *
from urllib.parse import urlparse
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
import requests,re,xml.etree.ElementTree as ET

HERE=Path(__file__).resolve().parent
DOWN=W/'downloads/inside_genes'
TAB=HERE/'results'
ARCHIVE='https://pmc-oa-opendata.s3.amazonaws.com/'


def main():
    DOWN.mkdir(exist_ok=True)
    s=requests.Session()
    s.mount('https://',HTTPAdapter(max_retries=Retry(total=4,backoff_factor=1.,
                       status_forcelist=[429,500,502,503,504])))
    article='PMC10230755'
    query=ARCHIVE+'?list-type=2&prefix='+article+'.'
    result=s.get(query,timeout=(12,45));result.raise_for_status()
    listing=ET.fromstring(result.content)
    print('archive',[(q.find('{*}Key').text,q.find('{*}Size').text) for q in listing.findall('{*}Contents')])
    key='GSE212847'
    url='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+key+'&targ=all&form=text&view=full'
    f=DOWN/(key+'.soft')
    if not f.exists():
        res=s.get(url,timeout=(20,180));res.raise_for_status()
        assert b'^SERIES = GSE212847' in res.content
        f.write_bytes(res.content)
    text=f.read_text()
    print(url,f.stat().st_size,hash_file(f))
    print([x for x in text.splitlines() if x.startswith('!Series_relation')][:14],flush=True)
    rows=[]
    for section in text.split('^SAMPLE = ')[1:]:
        gsm=section.splitlines()[0]
        def labels(k):
            return re.findall(r'^!Sample_'+k+r' = (.*)$',section,flags=re.M)
        title,=labels('title')
        files=labels('supplementary_file_[0-9]+')
        desc=labels('characteristics_ch1')
        proc=labels('data_processing')
        for address in (files or ['NONE']):
            if address.startswith('ftp:'):
                address=address.replace('ftp:','https:')
                assert urlparse(address).hostname=='ftp.ncbi.nlm.nih.gov'
            rows.append(dict(gsm=gsm,title=title,description=' | '.join(desc),processing=' | '.join(proc),
                           accession=' | '.join(labels('series_id')),file=address.split('/')[-1],url=address))
    d=pd.DataFrame(rows)
    assert d.gsm.nunique()>0
    print(len(d),d.gsm.nunique(),flush=True)
    print(d[['gsm','title','file']].to_string(index=False),flush=True)
    write(d,TAB/'nsd_inventory.tsv')
    write(pd.DataFrame([dict(source=url,file=f.name,size=f.stat().st_size,sha256=hash_file(f))]),TAB/'nsd_source.tsv')


if __name__=='__main__':main()
