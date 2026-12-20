# reviews/synthesis_partner_check/code/exact.py
"""Recompute weighted midranks at each omission and compare the same vs opposite gene directly."""
from paired import *

def estimates(v,w,c):
    # Compute weighted empirical mid-CDFs from the CDF with and without each chromosome.
    # Pre-sort once. Omitting a group alters every rank above every excluded value.
    draws=1+np.unique(c).size
    assert draws==20
    rows={}
    for term in ['F','T','H','S']:
        vals=[]
        for j in range(2):
            z=triple(v,j,term)
            w0=np.zeros((draws,3,len(w)))
            for col in range(3):
                arr=z[:,col]
                values,inv=np.unique(arr,return_inverse=True)
                mass=np.bincount(inv,weights=w)
                for h in range(draws):
                    idx=c==h
                    cmass=mass.copy()
                    if np.any(idx):
                        np.add.at(cmass,inv[idx],-w[idx])
                    cdf=(np.cumsum(cmass)-cmass/2)/cmass.sum()
                    w0[h,col]=cdf[inv]
            for h in [0,3,17]:
                sel=c!=h
                for col in range(3):
                    np.testing.assert_allclose(w0[h,col,sel],wrank(z[sel,col],w[sel]),atol=1e-9)
            cc=np.array([np.cov(w0[h],aweights=w*(c!=h),bias=True) for h in range(draws)])
            r=cc[:,0,1:]/np.sqrt(cc[:,0,0,None]*np.diagonal(cc,axis1=1,axis2=2)[:,1:])
            vals.append(r[:,0]-r[:,1])
        rows[term]=.5*(vals[0]+vals[1])
    rows['FminusT']=rows['F']-rows['T']
    return rows

def main():
    d,v=setup('grid')
    s,a=side(d);ss,aa=side(d,age='adult')
    src=table(OUT/'paired.tsv.gz')
    out=[]
    for name,sg,choices in [('any',np.sign(s-a),['lag','near']),
         ('repeat',np.where(np.sign(s-a)==np.sign(ss-aa),np.sign(s-a),0),['lag','near']),
         ('strong',np.select([s>1.5*a,a>1.5*s],[1,-1],default=0),['genes','lag','center']),
         ('both_strong',np.select([(s>1.5*a)&(ss>1.5*aa),(a>1.5*s)&(aa>1.5*ss)],[1,-1],default=0),['genes','lag'])]:
        for rule in choices:
            duo=strata(d,rule,sg)
            a1,b1=[estimates(v[ix],w,d.chrom_id.values[ix]) for ix,w in duo]
            diff={k:a1[k]-b1[k] for k in a1}
            for sideid,m in zip(['same','other','difference'],[a1,b1,diff],strict=True):
                for k,x in m.items():
                    r=src.query('selection==@name and matching==@rule and metric=="rho_gap" and target==@k and favored==@sideid')
                    assert len(r)==1
                    est,lo,hi=summary(x)
                    np.testing.assert_allclose(est,r.estimate.iloc[0],atol=1e-10)
                    out.append(dict(selection=name,matching=rule,favored=sideid,target=k,estimate=est,lower=lo,upper=hi,
                                    frozen_lower=r.genomic_lo.iloc[0],frozen_upper=r.genomic_hi.iloc[0],
                                    omitting_min=x[1:].min(),omitting_max=x[1:].max()))
            print(name,rule,summary(diff['FminusT']),flush=True)
    write(out,'exact.tsv')
    report('exact')

if __name__=='__main__':main()
