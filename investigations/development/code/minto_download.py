# investigations/development/code/minto_download.py
"""Minto et al. BMC Biology 2024, supplementary files. Store the source in work."""
import openpyxl
from list_geo import *
from public_peaks import LARGE,OUTD
MINT=W/"downloads/literature"
def file(k):
    return MINT/f"12915_2024_1989_MOESM{k}_ESM.xlsx"

def download(k):
    f=file(k)
    url="https://pmc-oa-opendata.s3.amazonaws.com/PMC11367862.1/"+f.name
    if not f.exists():
        r=requests.get(url,timeout=(20,120))
        r.raise_for_status()
        assert r.content[:2]==b'PK'
        f.write_bytes(r.content)
    book=openpyxl.load_workbook(f,read_only=True,data_only=True)
    ref=[]
    for s in book.worksheets:
        print(k,s.title,s.max_row,s.max_column,flush=True)
        lines=[]
        for row in s.iter_rows(min_row=1,max_row=4,values_only=True,max_col=min(s.max_column,25)):
            lines.append(' '.join(str(v)[:80] for v in row if v is not None))
        print('\n'.join(lines)[:460],flush=True)
        ref.append(dict(supplement=k,sheet=s.title,n=s.max_row,k=s.max_column,source=url,sha256=hash_file(f)))
    return ref

if __name__=="__main__":
    rows=[s for j in [2,4,5] for s in download(j)]
    write(pd.DataFrame(rows),OUTD/"minto_workbooks.tsv")
