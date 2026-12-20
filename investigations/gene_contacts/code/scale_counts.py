# investigations/gene_contacts/code/scale_counts.py
"""Does the direction of the three mean differences recur in the same genes?"""
import numpy as np
import pandas as pd
from inputs import read,save,TARGET
from strength import interval

def main():
    t=read(TARGET/'scale_genes.parquet').query("mass=='equal'")
    rows=[]
    for src in ['ac20','P21ratio']:
        u=t[t.local==src]
        hi=u[src+'_q'].eq(5).to_numpy()
        chrom=u.cc.to_numpy()
        assert hi.sum()==584 and len(u)==2922
        for label,suffixes in [('adult',['']),('both_batches',['_b1','_b2']),('P12',['_P12'])]:
            def value(k):
                return u[[k+s for s in suffixes]].to_numpy()
            for orient,sign in [('expected',1),('reverse',-1)]:
                h=sign*value('H')>0
                f=sign*value('F')<0
                tpos=sign*value('T')>0
                for key,p in [('H',h),('F',f),('T',tpos),('H_and_F',h&f),('H_and_T',h&tpos),('all_three',h&f&tpos)]:
                    event=p.all(axis=1)
                    def omit(z):
                        sums=np.bincount(chrom,weights=z.astype(float),minlength=20)[1:]
                        return np.r_[sums.sum(),sums.sum()-sums]
                    n1=omit(hi);n2=omit(~hi)
                    a=omit(event&hi);b=omit(event&~hi)
                    v=a/n1
                    w=b/n2
                    base=dict(reference=src,timing=label,pattern=orient,features=key,
                              top=int(a[0]),n_top=int(n1[0]),rest=int(b[0]),n_rest=int(n2[0]),
                              top_p=v[0],rest_p=w[0])
                    diff,lo,up=interval(100*(v-w))
                    base.update(delta=diff,d_lo=lo,d_hi=up)
                    if (a>0).all() and (b>0).all():
                        r,l,h0=np.exp(interval(np.log(v/w)))
                        base.update(ratio=r,ratio_lo=l,ratio_hi=h0)
                    rows.append(base)
    out=pd.DataFrame(rows)
    save(out,'scale_counts.tsv')
    print(out.query("features in ['H','all_three']").round(4).to_string(index=False))
    assert out.query("reference=='ac20' and timing=='adult' and pattern=='expected' and features=='H'").top.item()==447

if __name__=='__main__':
    main()
