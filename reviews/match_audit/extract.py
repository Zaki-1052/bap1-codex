# reviews/match_audit/extract.py
"""Recover sequence and integer counts for the union of the two disjoint arms."""
import hashlib
import sys
import os
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow as pa

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
R=Path(os.environ["RESEARCH"])
I=R/"investigations"
A=I/"acquisition/results"
W=Path(os.environ["WORK"])/"retained"
M=I/"regulatory_dna/results"
D=Path(__file__).resolve().parent
S=Path(os.environ["TMPDIR"])/"dyads.npz"
FIELDS=["num_mC","num_hmC","num_modC","num_C","num_total"]
LIB=pd.read_csv(A/"libraries.tsv",sep="\t")
assert list(LIB.offset)==list(range(16))

def digest(p,expected=None):
    with open(p,"rb") as handle:
        h=hashlib.file_digest(handle,"sha256").hexdigest()
    if expected is not None:
        assert h==expected,p
    print(p,h)
    return h

def version():
    print(sys.version,sys.executable,"numpy",np.__version__,"pandas",pd.__version__,"arrow",pa.__version__)

def load_panel():
    f=W/"acquisition/full_panel.parquet"
    digest(f)
    marks=["k4","ring","ac"]
    cols=["chrom","start","n","wide","clean"]+[f"{k}_{j}" for k in marks for j in ["d","pool"]]
    cols += [f"gain{e}{a}" for e in [1,2] for a in [1,2]]
    cols += [f"{k}{i}" for k in ["total","mc","hmc","cov"] for i in range(16)]
    x=pd.read_parquet(f,columns=cols,use_threads=False)
    assert x.wide.all() and x.clean.all() and x.n.min()>=5 and x.index.equals(pd.RangeIndex(len(x)))
    assert not x.duplicated(["chrom","start"]).any() and (x.start%500==0).all()
    x["KR"]=(x.k4_pool>=10)&(x.ring_pool>=10)&(x.ring_d>.5)&(x.k4_d>.5)
    x["Ac"]=(x.ac_pool>=10)&(x.ac_d<-.5)
    for e in [1,2]:
        for a in [1,2]:
            pre=x[[f"total{i}" for i in [e-1,e+1]]].to_numpy(float).mean(1)
            post=x[[f"total{i}" for i in [a+7,a+9]]].to_numpy(float).mean(1)
            np.testing.assert_array_equal(post-pre>=20,x[f"gain{e}{a}"])
    keep=x.filter(regex="^gain").any(axis=1)&(x.KR^x.Ac)
    return x[keep]

def prepare():
    x=load_panel()
    rows=[]
    tile=pd.read_csv(A/"tiles.tsv",sep="\t").set_index("chrom")
    motif=pd.read_csv(I/"sequence/results/grid.tsv",sep="\t").set_index("chrom")
    pieces=[]
    for c,t in x.groupby("chrom",sort=False):
        # Positive count and earlier support are established by the frozen motif grid.
        with np.load(W/f"cg/{c}.npz") as g:
            digest(W/f"cg/{c}.npz",tile.at[c,"grid"])
            ref=g["pos"]
            assert list(g["sample_id"])==list(LIB.sample_id)
        with np.load(W/f"sequence/{c}.npz") as g:
            digest(W/f"sequence/{c}.npz",motif.at[c,"sha256"])
            pos=g["pos"]
            code=g["codes"]
        assert np.diff(ref).min()>=2 and np.diff(pos).min()>=2
        loc=pd.Index(t.start).get_indexer(500*(pos//500))
        ok=loc>=0
        site=t.index.to_numpy()[loc[ok]]
        pos,code=pos[ok],code[ok]
        assert np.all((code>=0)&(code<4096))
        refid=ref.searchsorted(pos)
        np.testing.assert_array_equal(pos,ref[refid])
        arrays=[]
        for stage in ["P12","adult"]:
            p=W/f"quant/{stage}/{c}.npz"
            digest(p,tile.at[c,stage.lower()])
            with np.load(p) as g:
                assert list(g["sample_id"])==list(LIB.loc[LIB.stage.eq(stage),"sample_id"])
                assert list(g["fields"])==FIELDS
                raw=g["raw"]
                assert raw.shape==(len(ref),8,5)
                arrays.append(raw[refid,:,:4])
                del raw
        count=np.concatenate(arrays,axis=1)
        n=count[:,:,2]+count[:,:,3]
        assert n.min()>0 and count.min()>=0 and (count[:,:,:2].sum(2)<=count[:,:,2]).all()
        g=pd.DataFrame(n).groupby(site)
        np.testing.assert_array_equal(g.size().loc[t.index],t.n)
        np.testing.assert_array_equal(g.sum().loc[t.index],t[[f"cov{j}" for j in range(16)]])
        for j,f in enumerate(["mc","hmc","total"]):
            means=pd.DataFrame(100.*count[:,:,j]/n).groupby(site).mean().loc[t.index]
            np.testing.assert_array_equal(means.to_numpy("f4"),t[[f"{f}{s}" for s in range(16)]])
        pieces.append((site,pos,code,count))
        rows.append(dict(chrom=c,windows=len(t),dyads=len(site),max_depth=n.max(),min_depth=n.min()))
    out=pd.DataFrame(rows)
    print(out.sum(numeric_only=True))
    out.to_csv(D/"extraction.tsv",sep="\t",index=False)
    np.savez(S,**dict(zip(["site","pos","code","counts"],map(np.concatenate,zip(*pieces)),strict=True)))
    digest(S)

if __name__=="__main__":
    version()
    prepare()
