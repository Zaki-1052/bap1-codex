# investigations/inside_genes/nsd_sizes.py
"""Identify candidate published NSD1 in vivo data files and exact sizes before storage."""
from nsd_inventory import *
from concurrent.futures import ThreadPoolExecutor
import time

def check(r):
    assert r.url.startswith('https://ftp.ncbi.nlm.nih.gov/')
    for n in range(4):
        try:
            q=requests.head(r.url,timeout=(15,40))
            q.raise_for_status()
            assert int(q.headers['content-length'])>0
            return dict(series=r.series,file=r.file,url=r.url,size=int(q.headers['content-length']),
                        modified=q.headers.get('last-modified'))
        except requests.RequestException as exc:
            print(str(exc)[:200],flush=True)
            if n==3:raise
            time.sleep(2+n)


if __name__=='__main__':
    t=read(TAB/'nsd_supplements.tsv')
    v=t[(t.series=='GSE212843')|((t.series=='GSE212845')&t.file.str.contains('_CG_'))]
    with ThreadPoolExecutor(2) as workers:
        meta=pd.DataFrame(list(workers.map(check,v.itertuples())))
    print(meta[['file','size']].to_string(index=False),flush=True)
    print(meta.groupby('series')['size'].sum(),flush=True)
    write(meta,TAB/'nsd_sizes.tsv')
