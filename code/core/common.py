# research/code/core/common.py
"""Locations and mm10 interval utilities shared by the primary investigator."""
from pathlib import Path
import hashlib
import os
import numpy as np
import pandas as pd

R = Path(os.environ["RESEARCH"])
W = Path(os.environ["WORK"])
P = Path(os.environ["REPOS"])
M = P / "mariner_hi-c"
E = P / "early-modality"
D = M / "biomodal/downstream"
A = M / "biomodal/upstream/duet-1.5.0_evoC_Bap1_run_6bp"
ADULT = D / "modality/outputs/run-5/outputs_CG/Results"
EARLY = E / "Results"
G = Path(os.environ.get("LAB_PLOTS", "/data/rs_256/genomewide_plots"))
N = Path(os.environ.get("LAB_NORM", "/media/rs_256/normalization"))
L = Path(os.environ.get("LAB_2", "/data2/rs_256"))
Z = L / "genomewide_plots/260204_ap_bap1_normalized-control-mutant-late"
C = W / "retained/cg"
S = W / "retained/signal"
OUT = R / "results/core"
FA = W / "reference_data/mm10.fa"
AUTO = [f"chr{i}" for i in range(1,20)]
LENGTHS = pd.read_csv(str(FA)+".fai", sep="\t", header=None, index_col=0)[1].to_dict()
COLUMNS = ["chrom", "start", "end"]

def one(directory, pattern):
    files = list(directory.glob(pattern))
    if len(files) != 1:
        raise ValueError((directory,pattern,files))
    return files[0]

def hash_file(path):
    with open(path,"rb") as h:
        return hashlib.file_digest(h,"sha256").hexdigest()

def write(df,path,**kwargs):
    df.to_csv(path, sep="\t", index=False, na_rep="NA", **kwargs)

def read(path,**kwargs):
    return pd.read_csv(path, sep="\t", **kwargs)

def overlaps(start,end,starts,ends):
    """Return whether each query [start, end) intersects at least one reference interval."""
    return np.searchsorted(np.sort(starts),end,side="left") > np.searchsorted(np.sort(ends),start,side="right")

def overlap_mask(x,y):
    flag=np.zeros(len(x),bool)
    for chrom,i in x.groupby("chrom",observed=True).indices.items():
        g=y[y.chrom==chrom]
        flag[i]=overlaps(x.start.to_numpy()[i],x.end.to_numpy()[i],g.start,g.end)
    return flag

def bed(p):
    return read(p,header=None,names=COLUMNS,usecols=range(3))

def blacklists():
    return {"cre":bed(M/"tads/cre_artifact_blacklist.bed"), "artifact":bed(M/"abc/reference/mm10_merged_blacklist.bed")}

def qc_samples():
    df=[]
    for age,up in [("P12", E/"upstream"), ("adult", A)]:
        f=one(up/"reports", "*Summary.csv")
        s=pd.read_csv(f)
        assert len(s)==8 and s.sample_id.is_unique
        assert (s.groupby(["condition","sex"]).size()==2).all()
        assert s.condition.isin(["control","mutant"]).all()
        s["stage"]=age
        s["pipeline_source"]=str(up.relative_to(P))
        df.append(s.sort_values("sample_id"))
    s=pd.concat(df,ignore_index=True)
    assert s.sample_id.is_unique
    return s

def load_cg(chrom):
    """CpG zero-based coordinates and per-library 5mC, 5hmC fractions. Missing library calls are NaN."""
    with np.load(C/f"{chrom}.npz") as x:
        a=x["rates"].astype(np.float32)
        a[a<0]=np.nan
        return x["pos"], a / 1000

def cg_grid(chrom):
    """All-CpG support restricts condition and age comparisons to the same sequence."""
    pos,values=load_cg(chrom)
    i=np.isfinite(values).all(axis=(1,2))
    return pos[i],values[i]
