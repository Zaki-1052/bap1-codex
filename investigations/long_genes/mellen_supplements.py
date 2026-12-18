# investigations/long_genes/mellen_supplements.py
"""Locate Mellen et al. 2017 S1-S3 using the public EBI mirror and inventory sheets."""
from mellen_data import TAB,BASE
from common import *
import openpyxl,requests,json
from itertools import islice

def metadata(uri):
    r=requests.get(uri,timeout=(15,50))
    r.raise_for_status()
    return r.json()

def main():
    key='S-EPMC5604027'
    root='https://www.ebi.ac.uk/biostudies/api/v1/studies/'+key
    d=metadata(root)
    target=metadata(root+'/info')
    assert d['accno']==key and target['files']==3
    (BASE/'supplements.json').write_text(json.dumps([d,target],indent=2))
    rows=[]
    for entry in d['section']['files']:
        if isinstance(entry,list):
            assert len(entry)==1
            entry=entry[0]
        name=entry['path']
        assert name in [f'pnas.1708044114.sd0{i}.xlsx' for i in [1,2,3]]
        link=target['httpLink']+'/Files/'+name
        assert link.startswith('https://ftp.ebi.ac.uk/pub/databases/biostudies/S-EPMC/027/S-EPMC5604027/')
        dest=BASE/name
        if not dest.exists():
            r=requests.get(link,timeout=(20,120))
            r.raise_for_status()
            assert r.content.startswith(b'PK')
            dest.write_bytes(r.content)
        if 'size' in entry:assert int(entry['size'])==dest.stat().st_size
        h=hash_file(dest)
        book=openpyxl.load_workbook(dest,data_only=True,read_only=True)
        for tab in book:
            values=[' / '.join([str(v) for v in rr if v is not None]) for rr in islice(tab.values,5)]
            summary=' | '.join(values)
            rows.append(dict(file=name,sheet=tab.title,rows=tab.max_row,columns=tab.max_column,header=summary[:470],
                             url=link,size=dest.stat().st_size,sha256=h))
            print(name,tab.title,tab.max_row,tab.max_column,summary[:830],flush=True)
        book.close()
    write(pd.DataFrame(rows),TAB/'mellen_supplements.tsv')

if __name__=='__main__':main()
