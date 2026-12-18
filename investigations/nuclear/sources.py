# investigations/nuclear/sources.py
"""Look up public cerebellar Hi-C reference studies and locate their processed data."""
from common import *
import re,requests,subprocess,time
import zipfile
from xml.etree import ElementTree as ET
from urllib.parse import urljoin
from pathlib import Path
import openpyxl
import gzip

HOME=Path(__file__).resolve().parent
TAB=HOME/"results"
PUB=W/'downloads/nuclear'
CACHE=W/'retained/nuclear'
for p in [PUB,TAB,CACHE]:p.mkdir(exist_ok=True,parents=True)
LIT=W/'downloads/literature'
BASE="https://pmc-oa-opendata.s3.amazonaws.com/"
NAT="https://www.nature.com/articles/s41556-026-02043-2"
GEO="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
FTP="https://ftp.ncbi.nlm.nih.gov/geo/series"

requests_log=[]
def get(url,name,expected=None,params=None):
    dest=PUB/name
    if not dest.exists():
        for attempt in range(3):
            try:
                r=requests.get(url,params=params,timeout=(15,120))
                r.raise_for_status()
                if name.endswith(("xlsx",".docx")):assert r.content.startswith(b"PK")
                if name.endswith(".gz"):assert r.content.startswith(b"\x1f\x8b")
                if expected:assert r.content.startswith(expected),(name,r.content[:60])
                assert "recaptcha" not in r.text[:500].lower() if name.endswith(".html") else True
                dest.write_bytes(r.content)
                if 'ncbi' in url:time.sleep(.45)
                break
            except (requests.RequestException,AssertionError) as ex:
                print(name,attempt,type(ex).__name__,str(ex)[:175],flush=True)
                if attempt==2:raise
                time.sleep(3+attempt)
    record=dict(url=requests.Request('GET',url,params=params).prepare().url,name=name,size=dest.stat().st_size,sha256=hash_file(dest))
    requests_log.append(record)
    print(name,dest.stat().st_size,flush=True)
    return dest

def pmc(label):
    url=BASE+'?list-type=2&prefix='+label+'.'
    f=get(url,label+".xml")
    keys=[k.text for k in ET.parse(f).findall('.//{*}Key')]
    return [get(BASE+k,k.split('/')[-1]) for k in keys if k.endswith('.xlsx')]

def nature():
    page=get(NAT,'mega_landing.html').read_text()
    files=re.findall(r'href=["\x27](https://static-content.springer.com/esm/[^"\x27]+[.]xlsx)',page)
    assert files and all('41556_2026_2043' in f for f in files)
    return [get(link,link.split('/')[-1]) for link in dict.fromkeys(files)]

def geo(key):
    f=get(GEO,key+".txt",f"^SERIES = {key}".encode(),dict(acc=key,targ="self",form="text",view="full"))
    text=f.read_text()
    title=re.search('!Series_title = (.*)',text)[1]
    print(key,title,text.count("!Series_sample_id"),flush=True)
    uris=[u.replace("ftp://","https://") for u in re.findall("^!Series_supplementary_file = (.*)",text,flags=re.M)]
    records=[]
    for uri in uris:
        filename=uri.split('/')[-1]
        if key=='GSE246785' and 'human' in filename:continue
        records.append(dict(key=key,title=title,source=uri,name=filename))
        if filename.endswith('.txt'):get(uri,filename)
    return records

def families(key):
    f=get(f'{FTP}/{key[:-3]}nnn/{key}/soft/{key}_family.soft.gz',key+"_family.soft.gz")
    items=[]
    with gzip.open(f,'rt',errors='replace') as h:
        m=None
        for line in h:
            if line.startswith("^"):
                m=None
                if line.startswith('^SAMPLE = '):
                    m=dict(series=key,sample=line.strip().split(" = ")[1])
                    items.append(m)
            if m is None or not line.startswith('!Sample_'):continue
            k,_,v=line[8:].strip().partition(" = ")
            if re.fullmatch("supplementary_file_[0-9]+",k):
                k="supplementary_file"
            if k in ['title','source_name_ch1','characteristics_ch1','supplementary_file','library_strategy','description','data_processing','relation']:
                m[k]=((m[k]+" | ") if k in m else '')+v
    assert len(items)>0
    assert all("supplementary_file" in item for item in items)
    return pd.DataFrame(items)

def workbooks(files):
    inventory=[]
    for f in files:
        workbook=openpyxl.load_workbook(f,read_only=True,data_only=True)
        for sheet in workbook:
            rows=[]
            for item in sheet.iter_rows(max_row=4,max_col=10,values_only=True):
                rows.append(' / '.join(str(e)[:100] for e in item if e is not None))
            print(f.name,sheet.title,sheet.max_row,sheet.max_column,' | '.join(rows)[:160],flush=True)
            inventory.append(dict(file=f.name,sheet=sheet.title,rows=sheet.max_row,cols=sheet.max_column,first_rows=' | '.join(rows)[:500]))
        workbook.close()
    return pd.DataFrame(inventory)

if __name__=="__main__":
    import sys
    task=sys.argv[1]
    if task=="geo":
        groups=["GSE339045","GSE339012","GSE339015","GSE339018","GSE339044","GSE246785"]
        series=pd.DataFrame([row for g in groups for row in geo(g)])
        write(series,TAB/"series_sources.tsv")
        tables=pd.concat([families(g) for g in groups[1:]],ignore_index=True)
        write(tables,TAB/"public_samples.tsv.gz")
    elif task=="supplements":
        files=pmc("PMC12091228")+pmc("PMC11059189")
        write(workbooks(files),TAB/"other_sheets.tsv")
    elif task=="nature":
        write(workbooks(nature()),TAB/"mega_sheets.tsv")
    else:raise ValueError(task)
    write(pd.DataFrame(requests_log),TAB/(task+"_files.tsv"))
