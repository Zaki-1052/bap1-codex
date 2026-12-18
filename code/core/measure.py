# research/code/core/measure.py
"""Exact integration of interval signals and unweighted common-site CG fractions."""
import h5py
from common import *
from track_catalog import tracks

BASE=W/"retained/regions"
ADDITIONAL={"ub","ac","atac","me3","ring","genes","islands","ctcf"}

def prefix_at(prefix, v, loc, step):
    """Integral to zero-based coordinate loc using partial bins. Prefix is padded with an initial zero."""
    whole=loc//step
    adjust=(loc%step)*v[np.minimum(whole,len(v)-1)]
    return prefix[whole]*step+adjust

def binned_average(v, start, end, step=50):
    assert (start>=0).all() and (end<=len(v)*step).all() and (start<end).all()
    cum=np.empty(len(v)+1, dtype="f8")
    cum[0]=0
    np.cumsum(v,out=cum[1:],dtype="f8")
    return (prefix_at(cum,v,end,step)-prefix_at(cum,v,start,step))/(end-start)

def site_means(pos, rates, start, end):
    """Average fractions over identical sites for all samples. Allows zero sites (explicit NaN)."""
    i=np.searchsorted(pos,start)
    j=np.searchsorted(pos,end)
    n=j-i
    shape=(len(n),)+(1,)*(rates.ndim-1)
    denom=n.reshape(shape)
    cum=np.empty((len(pos)+1,*rates.shape[1:]),dtype=np.float64)
    cum[0]=0
    np.cumsum(rates,axis=0,out=cum[1:],dtype="f8")
    avg=np.full((len(n),*rates.shape[1:]),np.nan,dtype="f4")
    np.divide(cum[j]-cum[i],denom,out=avg,where=denom>0)
    return n,avg

def coordinates(name):
    if name in ("ub","ac","atac","me3","ring","genes","islands"):
        x=read(OUT/(name+".tsv.gz"))
    elif name=="ctcf":
        from regions import clean
        x=bed(M/"peaks/CTCF.bed")
        x=x[x.chrom.isin(AUTO)].drop_duplicates().reset_index(drop=True)
        x["center"]=(x.start+x.end)//2
        x=clean(x)
    else:
        raise ValueError(name)
    x["row"]=np.arange(len(x))
    return x

def table(name,window="body"):
    t=coordinates(name)
    if window=="body":
        pass
    elif window=="tss":
        t["start"]=t.tss-1000
        t["end"]=t.tss+1000
    elif window in ("core","near","local"):
        if "valid_summit" in t:
            t=t[t.valid_summit].copy()
        r=dict(core=200,near=500,local=2000)[window]
        t["start"]=t.center-r
        t["end"]=t.center+r+1
    else:
        raise ValueError(window)
    assert (t.start>=0).all() and (t.end<=t.chrom.map(LENGTHS)).all()
    return t.reset_index(drop=True)

def path(name,window="body"):
    return BASE/f"{name}_{window}.parquet"

def fetch(name,window="body",columns=None):
    a=pd.read_parquet(path(name,window),columns=columns)
    return a

def ecolumns():
    return [f"{s}_{mark}" for s in qc_samples().sample_id for mark in ["mc","hmc"]]

def cgrates(df):
    return df[ecolumns()].to_numpy(dtype="f8").reshape(-1,16,2)

def read_aggregation(file,subset=None):
    x=pd.read_parquet(file,columns=subset)
    return x

def track_order():
    return tracks().track.to_list()

def get_signal(chrom,track):
    with h5py.File(S/(track+".h5"),"r") as f:
        return f[chrom][:]

def pc_at(x,age):
    p=read(OUT/f"{age}_pc1.tsv.gz")
    y=p.set_index(["chrom","start"])
    ref=pd.MultiIndex.from_arrays([x.chrom,(x.center//25000)*25000])
    return y.reindex(ref).reset_index(drop=True)

def gc_and_calls(chrom, start, end):
    pos,values=load_cg(chrom)
    support=np.isfinite(values).all(axis=(1,2))
    count,rate=site_means(pos[support],values[support],start,end)
    nref=np.searchsorted(pos,end)-np.searchsorted(pos,start)
    return nref,count,rate

def table_set():
    ids=[(name,w) for name in ["ub","ac","atac","me3","ring"] for w in ("body","core","near","local")]
    ids+=[("genes","body"),("genes","tss"),("islands","body"),("ctcf","core")]
    return ids

def stacks(ids):
    return pd.concat([table(n,w)[COLUMNS+["row"]].assign(name=n,window=w) for n,w in ids],ignore_index=True)

