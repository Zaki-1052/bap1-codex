# research/code/core/pack_wgbs.py
"""Map shallow WGBS CpG counts onto the mm10 cytosine on the + strand."""
from common import *

COV=M/"biomodal/qc-compare/wgbs/bismark/methylation_calls/methylation_coverage"
SAMPLES=["ctrl_3139","ctrl_3200","mut_3201","mut_3391"]
TARGET=W/"retained/wgbs"

def extract():
    TARGET.mkdir(exist_ok=True,parents=True)
    fields=["chrom","start","end","percent","m","u"]
    positions={k:np.load(C/f"{k}.npz")["pos"] for k in AUTO}
    effect={k:np.zeros((len(v),4,2),np.int32) for k,v in positions.items()}
    qc=[];files=[];rejected=[]
    for i,sid in enumerate(SAMPLES):
        f=one(COV,f"Bap1_Math1_{sid}_*.deduplicated.bismark.cov.gz")
        x=read(f,header=None,names=fields,dtype={"chrom":"category","start":"i4","end":"i4","m":"i4","u":"i4"})
        assert np.all(x.start==x.end)
        assert (x.m+x.u>0).all()
        assert np.allclose(100*x.m/(x.m+x.u),x.percent)
        files.append(dict(sample_id=sid,file=str(f),bytes=f.stat().st_size,sha256=hash_file(f),n_rows=len(x)))
        for chrom,g in x[x.chrom.isin(AUTO)].groupby('chrom', observed=True):
            ref=positions[chrom]
            # Bismark coverage uses a 1-based C or the opposite strand's C aligned at reference G.
            pos=g.start.to_numpy()-1
            k=np.searchsorted(ref,pos,"right")-1
            dist=pos-ref[k]
            keep=(k>=0)&np.isin(dist,[0,1])
            # Only reference-CG observations can enter the dyad matrix.
            # First run hit 0.1004% mismatches on chr1. Retain the exact omitted set.
            rejected.append(g.loc[~keep].assign(sample_id=sid))
            if keep.mean()<0.99:
                raise ValueError((sid,chrom,keep.mean()))
            np.add.at(effect[chrom][:,i,0],k[keep],g.m.to_numpy()[keep])
            np.add.at(effect[chrom][:,i,1],k[keep],g.u.to_numpy()[keep])
            y=effect[chrom][:,i]
            assert np.array_equal(y.sum(axis=0),g.loc[keep,["m","u"]].sum(axis=0))
            qc.append(dict(sample_id=sid,chrom=chrom,n=len(pos),omitted=(~keep).sum(),omitted_m=g.m.to_numpy()[~keep].sum(),omitted_u=g.u.to_numpy()[~keep].sum(),n_forward=(dist==0).sum(),
                        n_reverse=(dist==1).sum(),n_dyads=(y.sum(axis=1)>0).sum(),m=y[:,0].sum(),u=y[:,1].sum(),
                        n_reads=y.sum(),maximum=y.sum(axis=1).max()))
    for chrom,counts in effect.items():
        np.savez_compressed(TARGET/f"{chrom}.npz",pos=positions[chrom],counts=counts,samples=np.array(SAMPLES))
    write(pd.concat(rejected,ignore_index=True),OUT/"wgbs_off_reference.tsv.gz")
    write(pd.DataFrame(files),OUT/"wgbs_samples.tsv")
    q=pd.DataFrame(qc)
    write(q,OUT/"wgbs_qc.tsv")
    print(q.groupby("sample_id").sum(numeric_only=True).drop(columns='maximum').to_string())

if __name__=="__main__":
    extract()
