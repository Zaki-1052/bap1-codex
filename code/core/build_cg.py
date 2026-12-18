# research/code/core/build_cg.py
"""Align per-library evoC tracks at reference CpGs, retaining call support."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from functools import partial
import pysam
import pyBigWig
from common import *

def cpg_sites(chrom):
    with pysam.FastaFile(str(FA)) as fa:
        seq=np.frombuffer(fa.fetch(chrom).upper().encode(),dtype=np.uint8)
    assert len(seq)==LENGTHS[chrom]
    return np.flatnonzero((seq[:-1]==67)&(seq[1:]==71)).astype(np.int32)

def make_matrix(chrom,samples):
    pos=cpg_sites(chrom)
    rates=np.full((len(pos),16,2),-1,np.int16)
    rows=[]
    for i,s in enumerate(samples.itertuples()):
        for k,field in enumerate(("mc","hmc")):
            name=P/getattr(s,field)
            with pyBigWig.open(str(name)) as bw:
                assert bw.chroms(chrom)==LENGTHS[chrom]
                a=np.asarray(bw.intervals(chrom))
            assert np.all(a[:,1]-a[:,0]==1) and np.all(np.diff(a[:,0])>0)
            assert np.min(a[:,2])>=0 and np.max(a[:,2])<=1
            idx=np.searchsorted(pos,a[:,0].astype(np.int32))
            found=(idx<len(pos)) & (pos[np.minimum(idx,len(pos)-1)]==a[:,0])
            if not found.all():
                raise ValueError((s.sample_id,chrom,'unexpected coordinates',(~found).sum(),a[~found][:3]))
            z=a[:,2]*1000
            assert np.abs(z-z.round()).max()<0.0001
            rates[idx,i,k]=z.round().astype(np.int16)
        assert np.array_equal(rates[:,i,0]<0,rates[:,i,1]<0)
        assert (rates[:,i].sum(axis=1)<=1001).all()
        r=rates[idx,i]
        rows.append(dict(chrom=chrom,sample_id=s.sample_id,n_reference=len(pos),n_calls=len(idx),
                         mean_mc=r[:,0].mean()/1000,mean_hmc=r[:,1].mean()/1000))
    complete=(rates[:,:,0]>=0).all(axis=1)
    for i,rec in enumerate(rows):
        r=rates[complete,i]
        rec.update(n_complete=complete.sum(),common_mc=r[:,0].mean()/1000,common_hmc=r[:,1].mean()/1000)
    np.savez(C/f"{chrom}.npz",pos=pos,rates=rates,sample_id=samples.sample_id.to_numpy('U'))
    print(chrom,len(pos),complete.sum(),flush=True)
    return rows

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--workers',type=int,default=5)
    ap.add_argument('--chroms',nargs='+',default=AUTO)
    ap.add_argument('--suffix',default='')
    args=ap.parse_args()
    C.mkdir(parents=True,exist_ok=True)
    OUT.mkdir(parents=True,exist_ok=True)
    samples=qc_samples()
    for field in ("mc","hmc"):
        samples[field]=[str((Path("bigwig" if s.stage=="P12" else "bigwig/bigwig") /
                             field / f"{s.sample_id}.genome.{field}_bedgraph.bw")) for s in samples.itertuples()]
    write(samples,R/"manifests"/f"evoc_samples{args.suffix}.tsv")
    with ThreadPoolExecutor(args.workers) as pool:
        pages=list(pool.map(partial(make_matrix,samples=samples),args.chroms))
    df=pd.DataFrame([r for page in pages for r in page])
    write(df,OUT/f"cg_completeness{args.suffix}.tsv")
    print(df.groupby("sample_id").sum(numeric_only=True)[["n_reference","n_calls","n_complete"]])

if __name__=="__main__":
    main()
