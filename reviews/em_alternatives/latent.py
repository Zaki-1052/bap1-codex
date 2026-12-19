# reviews/em_alternatives/latent.py
"""Moment constraints for genotype-invariant conditional orientation odds at each CpG."""
from study import np, pd, OUT, write, Study, Table, strata, blocks
from scipy.optimize import brentq


def groups(s,screen):
    gain=s.group(screen,'gain')
    both=s.group(screen,'gain_both')
    ac=s.group(screen,'gain_ac_loss')
    assert not ((both|ac)&~gain).any()
    return {'gain':gain, 'strong_A':gain&(abs(s.a)>=2), 'loss':s.group(screen,'loss'),
            'stable':s.group(screen,'stable'), 'gain_KR':both&~ac,
            'gain_Aclow':ac&~both,'gain_remainder':gain&~both&~ac}


def moments(x,z,x2=None,t=None):
    """x and z are control and mutant probabilities, each n x 2.

    With t given, use the opposite-sex control gap in place of the leading
    control gap. Otherwise x2 supplies unbiased second moments within pool.
    """
    c,v=x.T
    g,h=z.T
    dc=c-v
    dm=g-h
    pc,qc=c*(1-v),v*(1-c)
    pm,qm=g*(1-h),h*(1-g)
    if t is None:
        c2,v2=x2.T
        dc2=c2+v2-2*c*v
        dcpc=c2*(1-v)-c*(v-v2)
        dcqc=v*(c-c2)-v2*(1-c)
        dcv=c*v-v2
        lead=dc
    else:
        lead=t[:,0]-t[:,1]
        dc2=lead*dc
        dcpc=lead*pc
        dcqc=lead*qc
        dcv=lead*v
    np.testing.assert_allclose(dcpc-dcqc,dc2,atol=1.e-12)
    k=qm*dcpc-pm*dcqc
    r=lead*dm
    b=h*dc2-dm*dcv
    a=dc2-r-b
    return dict(d2=dc2,K=k,B=(pm+qm)*dc2/2,unchanged=r,fully_modified=b,unmodified=a)


def summarize(chrom,u):
    parts=blocks(chrom,n=np.ones(len(chrom)),**u)
    d2=parts['d2']
    assert d2.min()>0 and parts['B'].min()>0
    return dict(mean_D2_pp2=1.e4*d2/parts['n'],mean_K_pp4=1.e8*parts['K']/parts['n'],
                covariance_floor_pp2=1.e4*parts['K']/d2,
                fraction_floor=parts['K']/parts['B'],
                **{k:parts[k]/d2 for k in ['unchanged','fully_modified','unmodified']})


def example(start,end):
    """Exact illustration at aggregate proportions only."""
    f,u=start
    y,v=end
    theta=(f/(1-f))/(u/(1-u))
    curve=lambda x:theta*x/(1+x*(theta-1))
    low=lambda a:v*(1-a)
    high=lambda a:v+(1-v)*a
    error=lambda a:(1-v)*curve(low(a))+v*curve(high(a))-y
    alpha=brentq(error,0,1)
    p=np.array([low(alpha),high(alpha)])
    freq=np.array([1-v,v])
    assert 0<p.min()<p.max()<1
    np.testing.assert_allclose([freq@curve(p),freq@p],end,atol=1.e-11)
    np.testing.assert_allclose(curve(p)/(1-curve(p))/(p/(1-p)),theta)
    r=(y-v)/(f-u)
    b=v-r*u
    assert min(r,b,1-r-b)>0
    np.testing.assert_allclose(r*start+b,end)
    return dict(ctrl_F=f,ctrl_U=u,mut_F=y,mut_U=v,conditional_OR=theta,
                mix_prob_low=1-v,low_F=curve(p[0]),low_U=p[0],mix_prob_high=v,
                high_F=curve(p[1]),high_U=p[1],unchanged=r,fully_modified=b,unmodified=1-r-b)


def verify():
    rng=np.random.default_rng(12039)
    latent=rng.uniform(.01,.99,(101,2,10))   # CpG x genotype x state
    theta=np.exp(rng.normal(size=(101,1,1)))
    preferred=theta*latent/(1+(theta-1)*latent)
    avg=np.stack([preferred.mean(2),latent.mean(2)],axis=2)
    cov=(preferred*latent).mean(2)-avg[:,:,0]*avg[:,:,1]
    gap=avg[:,:,0]-avg[:,:,1]
    x,z=avg[:,0],avg[:,1]
    u=moments(x,z,x**2)
    np.testing.assert_allclose(u['K'],gap[:,0]**2*cov[:,1]-gap[:,0]*gap[:,1]*cov[:,0],atol=1.e-14)
    assert np.min(gap[:,0]**2*cov[:,1]-u['K'])>=-1.e-14
    r,a,b=rng.dirichlet([1,2,3],size=len(x)).T
    z=x*r[:,None]+b[:,None]
    u=moments(x,z,x**2)
    for key,stat in [('unchanged',r),('unmodified',a),('fully_modified',b)]:
        np.testing.assert_allclose(u[key],gap[:,0]**2*stat,atol=1.e-14)
    # Exact averaging over all two-draw distributions including repeated
    # C calls to verify every second-order correction.
    from itertools import product
    outcomes=np.array(list(product(range(3),repeat=2)),float)
    expected={k:np.zeros(len(x)) for k in u}
    for o in outcomes:
        occ=np.broadcast_to(o,x.shape)
        weight=np.prod((2-(occ!=1))*x**occ*(1-x)**(2-occ),axis=1)
        obs=moments(occ/2,z,occ*(occ-1)/2)
        for k in u:expected[k]+=obs[k]*weight
    for k in u:np.testing.assert_allclose(u[k],expected[k],atol=1.e-13)
    print('Verified latent identities, affine mixtures and expectation over all ordered count pairs at depth two.')


def main():
    verify()
    s=Study()
    latent=Table('latent',['group','minimum','method'])
    subset=Table('latent_strata',['start','change'])
    cases=[]
    raw=[]
    for pair,j,opp,screen in strata():
        for name,use in groups(s,screen).items():
            for cutoff in [2,3,5]:
                if cutoff!=3 and name not in ['gain','strong_A']:continue
                i=np.flatnonzero(use&(s.nmin>=cutoff))
                chrom=s.chrom[i]
                x,z=s.p[i,j],s.p[i,j+4]
                n=s.n[i,j]
                x2=x*(x*n-1)/(n-1)
                t=s.p[i,opp]
                for mode,u in [('same',moments(x,z,x2)),('other_sex',moments(x,z,t=t))]:
                    ans=summarize(chrom,u)
                    latent.add((name,cutoff,mode),pair,screen,ans,sites=len(i))
                    if name=='gain' and cutoff==3 and mode=='same':
                        start=t.mean(1)
                        change=s.p[i,opp+4].mean(1)-start
                        row=np.digitize(start.round(9),[.5,.8])
                        col=np.digitize(change.round(9),[-.1,.1])
                        for r in range(3):
                            for c in range(3):
                                take=(row==r)&(col==c)
                                assert take.sum()>100
                                spec=summarize(chrom[take],{k:v[take] for k,v in u.items()})
                                subset.add((r,c),pair,screen,spec,sites=take.sum())
                if name=='strong_A' and cutoff==3:
                    r=np.arange(len(i))
                    side=(s.a[i]<0).astype(int)
                    start,end=[np.array([q[r,side].mean(),q[r,1-side].mean()]) for q in (x,z)]
                    cases.append(dict(pair=pair,screen=screen,**example(start,end)))
                    raw.append([start,end])
        print('Compared',pair,screen)
    cases.append(dict(pair='average',screen='both',**example(*np.mean(raw,axis=0))))
    write(pd.DataFrame(cases),OUT/'mixture_examples.tsv',float_format='%.12g')
    print(cases[-1])
    ans=latent.finish()
    bins=subset.finish()
    print(ans.query("minimum==3 and metric in ['covariance_floor_pp2','fraction_floor','unchanged']").round(4).to_string(index=False))
    print(bins.pivot(index=['start','change'],columns='metric',values='value').round(4).to_string())


if __name__=='__main__':main()
