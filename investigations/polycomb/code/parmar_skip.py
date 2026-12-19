# investigations/polycomb/code/parmar_skip.py
"""Test that split alignment and uninterrupted single-thread alignment agree, including pair identities."""
from parmar_align import *
from tempfile import TemporaryDirectory
if __name__=='__main__':
    r=next(read(ROW).itertuples(index=False))
    folder,path=resolve(r)
    idx,start,end=ranges(r)[0]
    z,info=trim(r,folder,path,start,end)
    with TemporaryDirectory(dir=WORKING) as tmp:
        names=[Path(tmp)/(k+'.bin') for k in ['left','right','both']]
        a,b,c=[batch(z,Path(tmp),f,skip,n,1) for (skip,n),f in zip([(0,2000),(2000,3000),(0,5000)],names)]
        assert names[0].read_bytes()+names[1].read_bytes()==names[2].read_bytes()
        assert all(a[k]+b[k]==c[k] for k in METRICS)
        assert c['autosomes']>0
        print('Split sizes, endpoints, orientations and MAPQ agree for all 5000 pairs, retained',c['autosomes'],flush=True)
