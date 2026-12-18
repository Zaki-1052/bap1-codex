# research/code/core/external.py
"""Repeat interval quantification of Ferguson Lab measurements at a fixed external set of anchors."""
from measure import *
import argparse
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

def measure_set(folder,chrom):
    requests=pd.read_parquet(folder/"requests.parquet")
    x=requests.loc[requests.chrom==chrom].copy()
    a=x.start.to_numpy(dtype=int)
    b=x.end.to_numpy(dtype=int)
    assert (a>=0).all() and (b<=LENGTHS[chrom]).all() and (b>a).all()
    nref,n,cg=gc_and_calls(chrom,a,b)
    x["nref"]=nref
    x["ncg"]=n
    assert np.isfinite(cg[n>0]).all() and np.isnan(cg[n==0]).all()
    names=track_order()
    marks=np.empty((len(x),len(names)),dtype=np.float32)
    for j,track in enumerate(names):
        marks[:,j]=binned_average(get_signal(chrom,track),a,b)
    assert np.isfinite(marks).all() and marks.min()>=-1e-6
    x=pd.concat([x,pd.DataFrame(cg.reshape(len(x),-1),index=x.index,columns=ecolumns()),
                 pd.DataFrame(marks,index=x.index,columns=names)],axis=1)
    x.to_parquet(folder/f"{chrom}.parquet",index=True,compression="zstd")
    print(chrom,len(x),int(n.sum()),flush=True)

def run(f,chrom):
    subprocess.run([sys.executable,__file__,str(f),chrom],check=True)

def quantify(x,folder,windows,workers=5):
    folder=Path(folder)
    folder.mkdir(exist_ok=True,parents=True)
    assert x.index.equals(pd.RangeIndex(len(x))) and x.chrom.isin(AUTO).all()
    assert x.center.notna().all()
    x.to_parquet(folder/"anchors.parquet",index=False)
    parts=[]
    for win,r in windows.items():
        t=x[COLUMNS].copy()
        if r is not None:
            t["start"]=x.center-r
            t["end"]=x.center+r+1
        t["index_anchor"]=np.arange(len(x))
        t["window"]=win
        parts.append(t)
    requests=pd.concat(parts,ignore_index=True)
    requests.to_parquet(folder/"requests.parquet",index=False)
    with ThreadPoolExecutor(workers) as pool:
        list(pool.map(lambda c:run(folder,c),AUTO))
    obs=pd.concat([pd.read_parquet(folder/f"{c}.parquet") for c in AUTO]).sort_index()
    assert requests.equals(obs[requests.columns])
    for w in windows:
        d=obs[obs.window==w].copy().reset_index(drop=True)
        assert (d.index_anchor==d.index).all()
        d.to_parquet(folder/(w+".parquet"),index=False,compression="zstd")

if __name__=="__main__":
    measure_set(Path(sys.argv[1]),sys.argv[2])
