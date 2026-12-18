# investigations/contacts/code/band25.py
"""Coarsen per-library short cis contacts to 25 kb, preserving distance and orientation."""
from common import *
from contact_data import STUDY, map_path
import argparse
import pyarrow as pa

pa.set_cpu_count(1);pa.set_io_thread_count(1)
D=np.arange(1,81,dtype=np.int64) # 25 kb ... 2 Mb
LOC=CACHE/'band25'
LOC.mkdir(exist_ok=True)

def file25(age,scheme,chrom):
    return LOC/f'{age}_{scheme}_{chrom}.npz'

def coarsen(matrix,weights,okay):
    n=len(weights)//5
    w=np.r_[weights,np.zeros(405)]
    origin=np.arange(n)[:,None]*5
    target=origin+5*D[None,:]
    count=okay[:n*5].reshape(n,5).sum(axis=1)
    valid=np.r_[count>=4,np.zeros(81,dtype=bool)]
    good=valid[origin//5]&valid[target//5]
    total=np.zeros_like(target,dtype=float)
    for i in range(5):
        x=origin+i
        for j in range(5):
            y=target+j
            total+=matrix[x,y-x]*w[x]*w[y]
    nv=np.r_[count,np.zeros(81)]
    den=nv[origin//5]*nv[target//5]
    rates=np.divide(total,den,out=np.full_like(total,np.nan),where=good)
    exp=np.nanmean(rates,axis=0)
    assert np.isfinite(exp).all() and np.min(exp)>0
    out=rates/exp
    # Check a simple nested-loop version at random distances and anchors.
    eligible=np.argwhere(good)
    for i,k in eligible[np.random.default_rng(72601).choice(len(eligible),12,replace=False)]:
        j=i+D[k]
        vals=[matrix[u,v-u]*w[u]*w[v] for u in range(i*5,i*5+5) for v in range(j*5,j*5+5) if okay[u] and okay[v]]
        np.testing.assert_allclose(np.mean(vals)/exp[k],out[i,k],atol=1.e-10,rtol=1.e-10)
    return out,exp,good.sum(axis=0)

def run(age,scheme):
    meta=pd.read_parquet(STUDY/f'{age}_{scheme}_weights.parquet',use_threads=False)
    rows=[]
    for chrom in AUTOS:
        x=meta[meta.chrom==chrom]
        ok=x.valid.to_numpy()
        signal=[]
        for s in SAMPLES:
            w=x[s+'_weight'].to_numpy()*ok
            b=np.load(map_path(age,s,chrom),mmap_mode='r')
            assert np.isfinite(w).all()
            vals,exp,cnt=coarsen(b,w,ok)
            signal.append(vals.astype('f4'))
            rows.extend([(age,scheme,chrom,s,int(k*25000),n,y) for k,n,y in zip(D,cnt,exp,strict=True)])
        signal=np.stack(signal,axis=2)
        assert np.array_equal(np.isnan(signal).all(axis=2),np.isnan(signal).any(axis=2))
        np.savez(file25(age,scheme,chrom),observed_expected=signal,samples=np.array(SAMPLES))
        print(age,scheme,chrom,signal.shape,'finite',np.isfinite(signal[:,:,0]).sum())
    tsv(pd.DataFrame(rows,columns=['age','method','chrom','sample','bp','n','expectation']),f'band25_{age}_{scheme}.tsv.gz')
if __name__=='__main__':
    ap=argparse.ArgumentParser(); ap.add_argument('stage',choices=AGES)
    ap.add_argument('scheme',choices=['raw','vc','ice']); args=ap.parse_args()
    info()
    run(args.stage,args.scheme)
