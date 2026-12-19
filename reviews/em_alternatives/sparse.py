# reviews/em_alternatives/sparse.py
"""Can a small number of anomalous CpGs alone cause the lower observed orientation at strong A?"""
from study import np, pd, OUT, write, Study, Table, strata, blocks
from itertools import product
import math


def moments(p,x2):
    """CF, CO, MF, MO proportions and estimates of their squares."""
    (a,b,c,d),(u,v,w,z)=p.T,x2.T
    q2=1-2*p+x2
    r2=p-x2
    gap=(c-d)-(a-b)
    g2=gap**2+(x2-p**2).sum(1)
    det=(c*(1-d)*b*(1-a))-(d*(1-c)*a*(1-b))
    r2det=(w*v*q2[:,3]*q2[:,0])+(z*u*q2[:,2]*q2[:,1])-2*r2.prod(1)
    return {'gap':(gap,g2),'gap_lt_minus1':(gap+.01,g2+.02*gap+.01**2),'odds':(det,r2det)}


def check():
    # Exact integration over the four binomial observations, n=3 per arm.
    n=3
    y=np.array(list(product(range(n+1),repeat=4)))
    p=y/n
    values=moments(p,y*(y-1)/(n*(n-1)))
    choose=np.array([math.comb(n,k) for k in range(n+1)])
    for v in np.random.default_rng(351).random((20,4)):
        prob=np.prod(choose[y]*v**y*(1-v)**(n-y),axis=1)
        for key,(target,z) in moments(v[None,:],v[None,:]**2).items():
            np.testing.assert_allclose(z,target**2,atol=1.e-13)
            np.testing.assert_allclose([prob@a for a in values[key]],(target[0],z[0]),atol=1.e-13)
    print('All moment estimates agree with exact 4-way n=3 binomial integrals.')


def bounded(chrom,x,x2,scale,raw):
    w=blocks(chrom,n=np.ones(len(chrom)),first=x,second=x2,raw=raw)
    mu=w['first']/w['n']
    u=w['second']/w['n']
    z=w['raw']/w['n']
    assert (z>=u).all() and (z>mu**2).all(),(mu,u,z)
    def score(s,lam):
        return -2*lam*mu-lam**2*s
    return dict(first=mu,second=u,raw_second=z,fixed_lower=score(u,scale),
                signed_variance=u-mu**2,
                raw_fixed_lower=score(z,1 if scale==5 else 5),
                raw_optimized_lower=np.minimum(0.,mu)**2/z)


def main():
    check()
    s=Study()
    table=Table('sparse',['minimum','selection','comparison','endpoint'])
    for pair,j,opp,screen in strata():
        for cutoff,omit in [(3,False),(5,False),(3,True)]:
            keep=s.group(screen,'gain')&(np.abs(s.a)>=2)&(s.nmin>=cutoff)
            if omit:keep&=~np.isin(s.chrom,[6,8,14])
            i=np.flatnonzero(keep)
            side=(s.a[i]<0).astype(int)
            def compute(k):
                def oriented(x):
                    return np.column_stack([x[i,g,o] for g in [k,k+4] for o in [side,1-side]])
                y,n=oriented(s.y),oriented(s.n)
                return moments(y/n,y*(y-1)/(n*(n-1)))
            own,other=compute(j),compute(opp)
            for key,(x,x2) in own.items():
                a,b=other[key]
                for name,z,t in [('pair',x,x2),('sex_average',(x+a)/2,(x2+2*x*a+b)/4)]:
                    # The sex average occurs twice. This makes the four-pair
                    # reporting convention explicit. There are just two batches.
                    obs=bounded(s.chrom[i],z,t,30 if key=='odds' else 5,z**2)
                    obs["sex_difference_square"]=blocks(s.chrom[i],v=x2+b-2*x*a)["v"]/blocks(s.chrom[i],n=np.ones(len(i)))["n"]
                    if min(obs["signed_variance"])<=0:print("second moment conflict",pair,screen,cutoff,omit,name,key, np.nonzero(obs["signed_variance"]<=0)[0])
                    table.add((cutoff,'exclude_6_8_14' if omit else 'main',name,key),
                              pair,screen,obs,sites=len(i),windows=len(np.unique(s.window[i])))
        print('Checked',pair,screen)
    ans=table.finish()
    print(ans.query("minimum==3 and selection=='main'").round(6).to_string(index=False))


if __name__=='__main__':main()
