# investigations/polycomb/code/parmar_pilot.py
"""Verify SRA extraction and adapter detection over the first 3M spots."""
from parmar_align import *
if __name__=='__main__':
    r=next(read(ROW).itertuples(index=False))
    folder,path=resolve(r)
    data=json.loads((folder/'source.json').read_text())
    assert data['md5']==r.md5 and data['mtime']==path.stat().st_mtime_ns
    idx,start,end=ranges(r)[0]
    inputs,meta=trim(r,folder,path,start,end)
    print(r.accession,meta,flush=True)
