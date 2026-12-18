# investigations/spatial/site_panel.py
"""Align every CpG-locus opportunity across conditions and the similarly indexed WGBS dyads."""
import sys
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import subprocess
from matched import *
from pack_wgbs import SAMPLES, TARGET

STORAGE=MATRIX/"sites"
def enumerate_sites(pos, centers, radius=5000):
    starts=np.searchsorted(pos,centers-radius)
    ends=np.searchsorted(pos,centers+radius+1)
    size=ends-starts
    rows=np.repeat(np.arange(len(size)),size)
    starts_out=np.cumsum(size)-size
    sites=(starts-starts_out)[rows]+np.arange(len(rows))
    dist=pos[sites]-centers[rows]
    assert np.all(np.abs(dist)<=radius)
    return rows,sites,dist.astype(np.int16)

def load_anchors(mark="atac"):
    a=pd.read_parquet(MATRIX/f"{mark}.parquet")
    return a[a.selected].copy().reset_index(drop=True)

def collect(chrom,mark):
    a=load_anchors(mark)
    x=a[a.chrom==chrom]
    pos_all,values=load_cg(chrom)
    wg=np.load(TARGET/f"{chrom}.npz")
    assert np.array_equal(wg["pos"],pos_all) and list(wg["samples"])==SAMPLES
    assert np.array_equal(np.load(C/f"{chrom}.npz")["sample_id"],BIO.sample_id)
    rows,k,dist=enumerate_sites(pos_all,x.center.to_numpy())
    nr=len(k)
    observed=np.isfinite(values[k]).all(axis=(1,2))
    # Every opportunity appears once per anchor. Flanks of nearby elements can share sites.
    assert np.array_equal(np.bincount(rows[observed&(abs(dist)<=200)],minlength=len(x)),x.n_core)
    assert np.array_equal(np.bincount(rows[observed&(abs(dist)>500)&(abs(dist)<=2000)],minlength=len(x)),x.n_flank)
    d=pd.DataFrame(dict(idx=x.index.values[rows],row=x.row.to_numpy()[rows],pos=pos_all[k],dist=dist,complete=observed))
    obs=values[k].reshape(nr,-1)
    z=pd.DataFrame(np.where(np.isnan(obs),-1,np.rint(obs*1000)).astype(np.int16),columns=ecolumns())
    w=pd.DataFrame(wg["counts"][k].reshape(nr,-1),columns=[f"{s}_{n}" for s in SAMPLES for n in ["m","u"]])
    p=pd.concat([d,z,w],axis=1)
    p.to_parquet(STORAGE/f"{mark}_{chrom}.parquet",index=False,compression="zstd")
    print(mark,chrom,len(p),observed.sum(),flush=True)

def sites(mark,chrom,fields=None):
    d=pd.read_parquet(STORAGE/f"{mark}_{chrom}.parquet",columns=fields)
    return d

def child(chrom,mark):
    subprocess.run([sys.executable,__file__,mark,chrom],check=True)

if __name__=="__main__":
    STORAGE.mkdir(exist_ok=True,parents=True)
    mark=sys.argv[1]
    if len(sys.argv)==3:
        collect(sys.argv[2],mark)
    else:
        with ThreadPoolExecutor(5) as pool:
            list(pool.map(lambda c:child(c,mark),AUTO))
