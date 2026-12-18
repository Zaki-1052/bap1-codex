# investigations/variant/identity.py
"""Compare raw fragment midpoints to all adult H2A.Z-family tracks on two autosomes."""
from original import *
from measure import get_signal

def signal(c,r,n):
    x=get_signal(c,r.track)
    assert x.min()>=0 and len(x)>=20*n
    return x[:20*n].reshape(n,20).mean(axis=1,dtype=float)
def midpoint(c,r,n):
    # A separate computation from paired-fragment extraction. One read 1 per proper template.
    with pysam.AlignmentFile(r.bam,'rb') as h:
        a=np.fromiter((min(x.reference_start,x.next_reference_start)+(abs(x.template_length)-1)//2
             for x in h.fetch(c) if x.is_read1 and x.is_proper_pair and not x.is_secondary and
             not x.is_supplementary and x.template_length!=0),dtype=np.int64)
    assert len(a)>50000 and a.min()>=0 and a.max()<LENGTHS[c]
    return np.bincount(a//1000,minlength=n)[:n]

def centered(x):
    v=np.log1p(x/x.mean(axis=0))
    v-=v.mean(axis=0)
    return v/np.linalg.norm(v,axis=0)

def main():
    meta=read(RESULT/'bam_metadata.tsv')
    records=[]
    for c in ['chr19','chr10']:
        n=LENGTHS[c]//1000
        raw=np.column_stack([midpoint(c,r,n) for r in meta.itertuples()])
        tracks=np.column_stack([signal(c,r,n) for r in meta.itertuples()])
        scores=centered(raw).T@centered(tracks)
        for j,b in enumerate(meta.itertuples()):
            for k,v in enumerate(meta.itertuples()):
                records.append(dict(chrom=c,bam=b.name,track=v.track,nominal=b.track,
                    observed_pairs=int(raw[:,j].sum()),cor=scores[j,k],rank=int(1+(scores[j]>scores[j,k]).sum())))
        out=pd.DataFrame(records)
        best=out.loc[(out.chrom==c)&(out['rank']==1)]
        print(c,'unique matching',best.track.nunique(),'label match',best.nominal.eq(best.track).sum(),flush=True)
        print(best[['bam','track','cor']].round(3).to_string(index=False),flush=True)
    write(out,RESULT/'bam_matches.tsv')
    assert out['rank'].eq(1).sum()==2*len(meta)
if __name__=='__main__':main()
