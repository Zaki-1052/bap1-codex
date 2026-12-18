# research/code/core/bin_tracks.py
"""Repack each mm10 autosomal signal track on its original 50-bp grid for reuse."""
import argparse
import subprocess
from concurrent.futures import ThreadPoolExecutor
import sys
import h5py
import pyBigWig
from common import *
from track_catalog import tracks, path_for

def grid(bw, chrom):
    n=LENGTHS[chrom]
    assert n==bw.chroms(chrom), (n,bw.chroms(chrom))
    d=np.asarray(bw.intervals(chrom))
    a,b=d[:,0].astype(int),d[:,1].astype(int)
    assert np.all(b>a) and np.all(a[1:]>=b[:-1]), "overlap"
    assert np.isfinite(d[:,2]).all() and np.all(d[:,2]>=0)
    assert a[0]==0 and b[-1]==n and np.all(a[1:]==b[:-1]),(chrom,"incomplete coverage",a[0],b[-1],(a[1:]!=b[:-1]).sum())
    assert np.all(a%50==0),(chrom,"grid mismatch",np.unique(a%50))
    v=np.repeat(d[:,2].astype("f4"), (b+49)//50-a//50)
    assert len(v)==(n+49)//50
    # Independent exact range checks, with intervals intentionally off the bin grid.
    errors=[]
    rng=np.random.default_rng(4518+int(chrom[3:]))
    for start in rng.integers(3200000,n-100000,6):
        end=start+rng.integers(501,20089)
        prev=v[start//50:(end+49)//50].astype('f8')
        y=(prev.sum()*50 - start%50*prev[0] - (-end)%50*prev[-1])/(end-start)
        z=bw.stats(chrom,int(start),int(end),type="mean",exact=True)[0]
        errors.append(abs(y-z))
        assert np.isclose(y,z,atol=2e-5,rtol=5e-6), (chrom,start,end,y,z)
    return v, max(errors), len(a)

def run(row):
    path=path_for(row)
    dest=S/(row.track+".h5")
    tmp=W/"scratch"/(row.track+".h5")
    print(row.track,path,flush=True)
    assert path.stat().st_size==row.size
    data=[]
    with pyBigWig.open(str(path)) as bw, h5py.File(tmp,"w") as out:
        out.attrs["input"]=str(path)
        out.attrs["sha256"]=hash_file(path)
        out.attrs["track"]=row.track
        out.attrs["header_nBasesCovered"]=bw.header()["nBasesCovered"]
        for chrom in AUTO:
            v,err,nint=grid(bw,chrom)
            ds=out.create_dataset(chrom,data=v,chunks=(65536,),shuffle=True,compression="lzf")
            data.append([chrom,nint,len(v),v.mean(dtype="f8"),np.mean(v==0),*np.quantile(v,[.5,.9,.95,.99,.999,1]),err])
        out.attrs["qc_columns"]="chrom,n_intervals,n_bins,mean,f_zero,q50,q90,q95,q99,q999,max,max_error"
        out.attrs["qc"]=np.array([d[1:] for d in data])
    tmp.replace(dest)
    print("done",row.track,flush=True)

def child(track):
    proc=subprocess.run([sys.executable,__file__,"--child",track], check=False)
    return proc.returncode

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--child")
    p.add_argument("--workers",type=int,default=6)
    p.add_argument("--resume",action="store_true")
    p.add_argument("--pilot",action="store_true")
    args=p.parse_args()
    S.mkdir(exist_ok=True,parents=True)
    t=tracks()
    if args.child:
        run(next(t.loc[t.track==args.child].itertuples()))
        return
    if args.pilot:
        t=t.drop_duplicates(["mark","stage"])
    which=[track for track in t.track if not (args.resume and (S/(track+".h5")).exists())]
    print("Processing",len(which),"of",len(t),flush=True)
    with ThreadPoolExecutor(args.workers) as pool:
        statuses=list(pool.map(child,which))
    failed=[a for a,b in zip(which,statuses) if b]
    if failed:
        raise RuntimeError(f"unresolved tracks {failed}")
    records=[]
    for track in t.track:
        with h5py.File(S/(track+".h5"),"r") as f:
            assert set(f.keys())==set(AUTO) and f.attrs["track"]==track
            df=pd.DataFrame(f.attrs["qc"],columns=f.attrs["qc_columns"].split(",")[1:])
            df.insert(0,"chrom",AUTO)
            df.insert(0,"track",track)
            df["sha256"]=f.attrs["sha256"]
            df["original_coverage_header"]=f.attrs["header_nBasesCovered"]
            records.append(df)
    results=pd.concat(records,ignore_index=True)
    write(results,OUT/("tracks_pilot.tsv" if args.pilot else "tracks_qc.tsv"))
    print(len(records),"tracks complete. Max error",results.max_error.max())

if __name__=="__main__":
    main()
