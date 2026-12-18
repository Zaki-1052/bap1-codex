# research/code/core/measure_all.py
"""Quantify the fixed panels and tiled genome. Use one process per chromosome at a time."""
import argparse
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from measure import *

TEMP=W/"scratch/panels"
def measure(chrom):
    q=pd.read_parquet(TEMP/(chrom+".parquet"))
    q["tile"]=False
    a=np.arange(0,LENGTHS[chrom],1000)
    tiles=pd.DataFrame(dict(chrom=chrom,start=a,end=np.minimum(a+1000,LENGTHS[chrom]),tile=True))
    df=pd.concat([q[COLUMNS+["tile"]],tiles],ignore_index=True)
    start=df.start.to_numpy()
    end=df.end.to_numpy()
    nref,n,values=gc_and_calls(chrom,start,end)
    df["nref"]=nref
    df["ncg"]=n
    names=ecolumns()
    var=track_order()
    sig=np.empty((len(var),len(df)),dtype=np.float32)
    for i,track in enumerate(var):
        sig[i]=binned_average(get_signal(chrom,track),start,end)
    z=pd.concat([df,pd.DataFrame(values.reshape(len(n),-1),columns=names),pd.DataFrame(sig.T,columns=var)],axis=1)
    assert np.isfinite(sig).all() and (sig>=-1e-7).all()
    assert np.isfinite(values[n>0]).all() and np.isnan(values[n==0]).all()
    assert n[len(q):].sum()==read(OUT/"cg_completeness.tsv").query("chrom==@chrom").iloc[0].n_complete
    z[z.tile].drop(columns="tile").to_parquet(BASE/"tiles"/(chrom+".parquet"),index=False,compression="zstd")
    y=z[~z.tile].drop(columns="tile").copy()
    y["idx"]=q.idx
    y.to_parquet(TEMP/(chrom+"_signals.parquet"),index=False,compression="zstd")
    print(chrom,len(y),len(tiles),int(n[len(q):].sum()),flush=True)

def child(chrom):
    subprocess.run([sys.executable,__file__,"--child",chrom],check=True)

def combine(ids,allregs):
    whole=pd.concat([pd.read_parquet(TEMP/(chrom+"_signals.parquet")) for chrom in AUTO],ignore_index=True)
    whole=whole.sort_values("idx").reset_index(drop=True)
    assert np.array_equal(whole.idx,np.arange(len(allregs)))
    assert whole[COLUMNS].equals(allregs[COLUMNS])
    qc=[]
    for n,w in ids:
        sel=(allregs.name==n)&(allregs.window==w)
        a=whole.loc[sel].reset_index(drop=True)
        b=table(n,w)
        assert a[COLUMNS].equals(b[COLUMNS])
        frame=pd.concat([b,a.drop(columns=COLUMNS+["idx"])],axis=1)
        frame.to_parquet(path(n,w),index=False,compression="zstd")
        qc.append(dict(name=n,window=w,rows=len(frame),n_common_positive=(frame.ncg>0).sum(),
                    n_all=frame.nref.sum(),n_common=frame.ncg.sum(),path=path(n,w).name))
    d=pd.DataFrame(qc)
    write(d,OUT/"panel_summary.tsv")
    print(d.to_string(index=False),flush=True)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--child")
    ap.add_argument("--workers",type=int,default=5)
    ap.add_argument("--resume",action="store_true")
    args=ap.parse_args()
    if args.child:
        return measure(args.child)
    (BASE/"tiles").mkdir(exist_ok=True,parents=True)
    TEMP.mkdir(exist_ok=True,parents=True)
    ids=table_set()
    x=stacks(ids)
    print(len(x),"interval requests across tracks",flush=True)
    x["idx"]=np.arange(len(x))
    run=[]
    for chrom in AUTO:
        y=x[x.chrom==chrom].reset_index(drop=True)
        if args.resume and (TEMP/(chrom+"_signals.parquet")).is_file():
            assert y.equals(pd.read_parquet(TEMP/(chrom+".parquet")))
        else:
            y.to_parquet(TEMP/(chrom+".parquet"),index=False)
            run.append(chrom)
    with ThreadPoolExecutor(args.workers) as pool:
        list(pool.map(child,run))
    combine(ids,x)

if __name__=="__main__":
    main()
