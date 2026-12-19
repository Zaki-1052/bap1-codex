# reviews/em_alternatives/links.py
"""Finite-depth tests of level shifts under a common monotone link or fixed hazard ratio."""
from study import np, pd, OUT, write, Study, Table, strata, blocks
from math import comb
from scipy import stats
from numpy.polynomial import Chebyshev, Polynomial


def bernstein_from_power(p,d):
    """P(x) = sum_k Bernstein(k, d, x)*b[k]."""
    return np.array([sum(coef*comb(k,j)/comb(d,j) for j,coef in enumerate(p.coef) if j<=k)
                     for k in range(d+1)])


def hazard_envelope(d):
    """Approximate -p*(1-p)^2*log(1-p) by degree d. Uniform error <= eps*p."""
    p=Polynomial([0.,1.])
    q=1-p
    # log(q) with x=2q-1 in [-1,1], Chebyshev coefficients c0=-2log(2),
    # ck=2*(-1)^(k-1)/k for k>=1. The degree m=d-1 truncation of
    # -q^2*log(q) depends only on c through order m+2.
    m=d-1
    j=np.arange(1,m+3)
    c=Chebyshev(np.r_[-2*np.log(2),2*(-1.)**(j-1)/j])
    f=(-Chebyshev([.5,.5])**2*c).truncate(m+1)
    # For k>=3 the omitted coefficients times (-1)^k are
    # 3 / (k*(k^2-1)*(k^2-4)), all positive. Their sum is the approximation
    # error at x=-1 because the exact weighted log tends to zero there.
    ks=np.arange(3,m+1,dtype=float)
    np.testing.assert_allclose(f.coef[3:]*(-1.)**ks,3/(ks*(ks**2-1)*(ks**2-4)),atol=1.e-12)
    eps=abs(f(-1.))+1.e-10
    a=p*f.convert(kind=Polynomial)(2*q-1)
    b=p*q**2
    beta=bernstein_from_power(a,d)
    gamma=bernstein_from_power(b,d)
    # Direct grid check including both endpoints, plus the coefficient identity above.
    u=np.linspace(0.,1.,10001)
    design=stats.binom.pmf(np.arange(d+1)[None,:],d,u[:,None])
    u1=np.maximum(1-u,1.e-50)
    v=-u*(1-u)**2*np.log(u1)
    assert np.max(abs(design@beta-v)-u*eps)<2.e-10
    np.testing.assert_allclose(design@gamma,u*(1-u)**2,atol=1.e-12)
    return beta,gamma,eps


def sample_prob(y,n,d):
    """Probability of each count in d draws without replacement from n calls, y marked."""
    assert n.min()>=d and y.min()>=0 and (y<=n).all()
    def falling(x):
        t=np.ones((*x.shape,d+1),float)
        t[...,1:]=x[...,None]-np.arange(d)
        return np.cumprod(t,axis=-1)
    vals=falling(y)*falling(n-y)[...,::-1]/falling(n)[...,-1:]*np.array([comb(d,k) for k in range(d+1)])
    assert vals.min()>=0
    np.testing.assert_allclose(vals.sum(-1),1.,atol=1.e-10)
    np.testing.assert_allclose(vals@(np.arange(d+1)/d),y/n,atol=1.e-10)
    return vals


def subsample_functions(prob,d,weight):
    """Return E[w(P)], E[w(P)*Pr(Bin(k,P)>=t)] in Bernstein form per strand."""
    if weight:
        deg=d-2
        # Two specified draws must be opposite, followed by the monotone threshold
        # on the remaining draws. Conditional on k positives among all d draws,
        # the first condition has probability k*(d-k)/(d*(d-1)) in one order.
        k=np.arange(1,d)
        freq=prob[...,1:d]*k*(d-k)*4/(d*(d-1))
        z=freq.sum(-1)
    else:
        deg=d
        freq=prob
        z=np.ones(prob.shape[:-1])
    v=np.cumsum(freq[...,::-1],axis=-1)[...,::-1][...,1:]
    assert v.shape==(*prob.shape[:-1],deg)
    return z,v


def signed_gap(numer,weights):
    """CF,CU,MF,MU ordered. Apply the same nuisance weight to every term."""
    def weighted(k):
        return numer[:,k]*np.prod(np.delete(weights,k,axis=1),axis=1)[:,None]
    return weighted(0)-weighted(1),weighted(2)-weighted(3)


def determinant(prob,d,beta,gamma,eps):
    a=prob@beta
    b=prob@gamma
    margin=eps*(prob@(np.arange(d+1)/d))
    def side(i,j,k,l):
        # w*lambda of i and j bracketed above by u, and below by u-2*margin.
        ui=a[:,i]+margin[:,i]
        uj=a[:,j]+margin[:,j]
        base=b[:,k]*b[:,l]
        point=a[:,i]*a[:,j]
        high=ui*uj
        low=high-2*(margin[:,i]*uj+margin[:,j]*ui)
        return base*point,base*low,base*high
    return side(2,1,3,0),side(3,0,2,1)


def check(d,beta,gamma,eps):
    y=np.arange(21,dtype=int)
    n=np.full_like(y,20)
    pr=sample_prob(y,n,d)
    np.testing.assert_allclose(pr,stats.hypergeom.pmf(np.arange(d+1)[None,:],20,y[:,None],d),atol=1.e-10)
    p=np.array([.01,.2,.3,.6,.75,.86,.95,.99])
    prob=stats.binom.pmf(y[None,:],20,p[:,None])
    for weight in [True,False]:
        z,v=subsample_functions(pr,d,weight)
        theory=4*p*(1-p) if weight else np.ones_like(p)
        np.testing.assert_allclose(prob@z,theory,atol=1.e-10)
        degree=v.shape[1]
        np.testing.assert_allclose(prob@v,theory[:,None]*stats.binom.sf(np.arange(degree)[None,:],degree,p[:,None]),atol=1.e-10)
    # Two heterogeneous fixed-hazard trajectories, exact expectation over counts.
    lam=np.array([[.9,1.8,1.08,2.16],[1.,.3,2.,.6]])
    v=1-np.exp(-lam)
    pr_v=stats.binom.pmf(y[None,None,:],20,v[...,None])@pr
    (a,l,u),(b,m,w)=determinant(pr_v,d,beta,gamma,eps)
    assert np.all(l<=w) and np.all(u>=m)
    print('d',d,'weighted-log approximation error <=',eps,'times p. Distribution and invariant-hazard checks passed.')


def run(s,bern,hz,d,beta,gamma,eps,where,pair,j,screen,degree,group,label,score):
    i=np.flatnonzero(where)
    assert len(i)>300
    side=(score[i]<0).astype('int64')
    def oriented(x):
        return np.column_stack([x[i,k,orient] for k in [j,j+4] for orient in [side,1-side]])
    chrom=s.chrom[i]
    prob=sample_prob(oriented(s.y),oriented(s.n),d)
    info=dict(sites=len(i),windows=len(np.unique(s.window[i])))
    for w in [0,1]:
        z,f=subsample_functions(prob,d,w)
        c,m=signed_gap(f,z)
        # Binomial-tail links average to the identity on [0,1].
        deg=c.shape[1]
        if w==0:
            p=oriented(s.p)
            np.testing.assert_allclose(c.mean(1),p[:,0]-p[:,1],atol=1.e-10)
            np.testing.assert_allclose(m.mean(1),p[:,2]-p[:,3],atol=1.e-10)
        for k in range(deg+1):
            cg=c[:,k-1] if k else c.mean(1)
            mg=m[:,k-1] if k else m.mean(1)
            a=blocks(chrom,ctrl=cg,mut=mg,mass=np.prod(z,axis=1),n=np.ones(len(i)))
            b={key:100*a[key]/a['mass'] for key in ['ctrl','mut']}
            b['change']=b['mut']-b['ctrl']
            b['weight_fraction']=a['mass']/a['n']
            bern.add((group,label,d,degree,w,deg,k),pair,screen,b,**info)
    (a,l,u),(b,m,w)=determinant(prob,d,beta,gamma,eps)
    parts=blocks(chrom,positive=a,negative=b,pos_low=l,pos_high=u,neg_low=m,neg_high=w,n=np.ones(len(i)))
    assert min(v.min() for v in parts.values())>0
    meas={k:v/parts['n'] for k,v in parts.items() if k!='n'}
    meas['log2_cross']=np.log2(parts['positive']/parts['negative'])
    meas['log2_low']=np.log2(parts['pos_low']/parts['neg_high'])
    meas['log2_high']=np.log2(parts['pos_high']/parts['neg_low'])
    hz.add((group,label,d,degree),pair,screen,meas,eps=eps,**info)


def main():
    s=Study()
    keys=['group','orientation','draws','support']
    bern=Table('bernstein',keys+['weighted','degree','threshold'])
    hz=Table('hazard',keys)
    coefficients=[]
    for d in [5,8,12]:
        beta,gamma,eps=hazard_envelope(d)
        check(d,beta,gamma,eps)
        for k in range(d+1):
            coefficients.append(dict(d=d,k=k,weighted_hazard=beta[k],weight=gamma[k],margin=eps*k/d))
        for pair,j,opp,screen in strata():
            within=s.n[:,[j,j+4]].min((1,2))>=d
            scenarios=[('gain','strong_A',s.a,'pair',within)]
            if d==8:
                scenarios+=[('gain','strong_A',s.a,'all',s.nmin>=d),
                            ('stable','strong_A',s.a,'pair',within),
                            ('gain','shift_A',s.shift,'pair',within)]
            for group,orient,score,support,depth in scenarios:
                keep=s.group(screen,group)&(abs(score)>=2)&depth
                run(s,bern,hz,d,beta,gamma,eps,keep,pair,j,screen,support,group,orient,score)
        print('Done draws',d)
    write(pd.DataFrame(coefficients),OUT/'hazard_coefficients.tsv',float_format='%.14g')
    b=bern.finish()
    h=hz.finish()
    print(b.query("metric=='change' and group=='gain' and orientation=='strong_A' and support=='pair'").round(4).to_string(index=False))
    print(h[h.metric.str.startswith('log2')].round(4).to_string(index=False))


if __name__=='__main__':main()
