# investigations/polycomb/code/input_sources.py
"""Compare run-level metadata for highly concordant public control inputs."""
from helpers import *
from xml.etree import ElementTree
import requests, re

def run():
    examined=[]
    for path,gsm in [('ramesh/GSE223485_gsm.txt','GSM6957476'),('specificity/GSE329815_gsm.txt','GSM9722306')]:
        entry=(RET/path).read_text().split('^SAMPLE = '+gsm)[1].split('^SAMPLE')[0]
        srx=re.search(r'!Sample_relation = SRA: .+?term=(SRX\d+)',entry)[1]
        biosample=re.search(r'!Sample_relation = BioSample: .+/(SAMN\d+)',entry)[1]
        title=re.search(r'!Sample_title = (.+)',entry)[1].strip()
        examined.append((gsm,title,srx,biosample))
    url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    data=requests.get(url,params=dict(db='sra',id=','.join(k[2] for k in examined),retmode='xml'),timeout=(30,100))
    print(data.url,data.status_code)
    data.raise_for_status()
    source=RET/'matlik/shared_input.xml'
    source.write_bytes(data.content)
    print(source,hash_file(source))
    rows=[]
    tree=ElementTree.fromstring(data.content)
    for exp in tree.iter('EXPERIMENT_PACKAGE'):
        s=exp.find('EXPERIMENT').get('accession')
        gsm,title,srx,bio=next(x for x in examined if x[2]==s)
        for r in exp.iter('RUN'):
            print(gsm,title,r.attrib['accession'],r.get('total_spots'),r.get('total_bases'),r.get('size'))
            for f in r.iter('SRAFile'):
                if f.get('supertype')!='Original':continue
                rows.append(dict(gsm=gsm,title=title,experiment=srx,biosample=bio,run=r.get('accession'),spots=r.get('total_spots'),
                   bases=r.get('total_bases'),original=f.get('filename'),bytes=f.get('size'),md5=f.get('md5')))
    out=pd.DataFrame(rows)
    print(out.to_string(index=False))
    assert out.gsm.nunique()==2
    write(out,TAB/'regional_input_sources.tsv')
if __name__=='__main__':run()
