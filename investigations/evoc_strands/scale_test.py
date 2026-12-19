# investigations/evoc_strands/scale_test.py
"""Test whether a scalar reduction of strand asymmetry rescues a linear timing model."""
from observed import *
from scipy.stats import t as student

KEYS=['T','H','M']
LEVELS=['earlier','later','mutant']


def physical(y,n,mode,x_other=None):
    # State vectors without a strand orientation score. The products are
    # invariant when the physical strands are both interchanged.
    T=y[...,0]
    H=y[...,2]
    x=T.mean(-1)
    t=T[...,0]-T[...,1]
    h=H[...,0]-H[...,1]
    y0,c,m=x.T
    t0,tc,tm=t.T
    h0,hc,hm=h.T
    if mode=='other':
        mt=tm*x_other
        mh=hm*x_other
    elif mode=='raw':
        mt=tm*m
        mh=hm*m
    elif mode=='corrected':
        # H is contained in T. Remove the contribution of one call to
        # both factors in the same sample and strand of the product.
        assert n.min()>=2
        bias=.5*(1-T[:,2])/(n[:,2]-1)
        mt=m*tm-(bias[:,0]*T[:,2,0]-bias[:,1]*T[:,2,1])
        mh=m*hm-(bias[:,0]*H[:,2,0]-bias[:,1]*H[:,2,1])
    else:raise ValueError(mode)
    # B_g=(m-y0)*g_control + (c-m)*g_early.
    # tm B_h - hm B_t, after exact within-control cancellation.
    a=(mt-tm*y0)*hc+(tm*c-mt)*h0
    b=(mh-hm*y0)*tc+(hm*c-mh)*t0
    if mode=='raw':
        bt=(c-y0)*tc+(m-c)*(tc-t0)
        bh=(c-y0)*hc+(m-c)*(hc-h0)
        np.testing.assert_allclose(a-b,tm*bh-hm*bt,atol=1.e-10)
    # Also express the same test as a determinant using (x,t,h) coordinates.
    return np.column_stack([a,b,a-b])*100**3


def synthetic():
    # Each CpG has a different progress and a different multiplier.
    rng=np.random.default_rng(27408)
    q=rng.uniform(.45,.7,(8000,3,2,4))
    q[...,2]=rng.uniform(.09,.28,(8000,3,2))
    x=rng.uniform(.1,.9,(len(q),1,1))
    a=rng.uniform(.3,1,(len(q),1,1))
    next_y=q[:,0]+x*(q[:,1]-q[:,0])
    q[:,2]=a*next_y+(1-a)*next_y.mean(axis=1,keepdims=True)
    np.testing.assert_allclose(physical(q,None,'raw')[:,2],0.,atol=1.e-7)
    # Independent enumeration of the expected product for each orientation
    # and a depth of three calls. Marginal T and H are nested outcomes.
    import itertools
    t=.67;h=.35
    obs=np.array(list(itertools.product([0,1,2],repeat=3)))
    mass=np.prod(np.array([1-t,t-h,h])[obs],axis=1)
    f=(obs>0).mean(1)
    g=(obs==2).mean(1)
    np.testing.assert_allclose([(f*g-g*(1-f)/2)@mass,(f*f-f*(1-f)/2)@mass],[t*h,t*t],atol=1.e-10)
    print('Heterogeneous progression and gap multiplier verified. Nested products verified at depth 3.',flush=True)


def gram(x,y,ch):
    z=np.column_stack([x,y])
    edges=ch.searchsorted(np.arange(1,21))
    return np.stack([z[a:b].T@z[a:b] for a,b in zip(edges[:-1],edges[1:])])


def train(x,y,ch):
    # Each row of y contains [CF,MF,CM,MM] (F/M refer to sex).
    m=gram(x,y,ch)
    folds=np.ones((20,19))
    folds[1:]-=np.eye(19)
    pack=np.einsum('ij,jkl->ikl',folds,m)
    omit=pack[:,None]-folds[:,:,None,None]*m[None]
    base=omit[:,:,:7,:7]
    b=np.linalg.solve(base,omit[:,:,:7,7:])
    primary=b[:,:,1]
    if not np.all(primary[:,:,[0,2]].mean(2)>.05):raise ValueError('Control slope near zero')
    scale=primary[:,:,[1,3]].mean(2)/primary[:,:,[0,2]].mean(2)
    cross=omit[:,:,7:,7:]
    c=cross[:,:,0,2]
    both=.5*(cross[:,:,0,3]+cross[:,:,1,2])
    assert c.min()>0
    return {'A':scale,'profile':both/c,'original':np.ones_like(scale)},folds


def weighted_fit(x,y,ch,scale,folds):
    # Fit the residual strand slope on the evaluation chromosomes after
    # multiplying control values by the training factor for that chromosome.
    base=gram(x,y,ch)
    xtx=np.einsum('ij,jkl->ikl',folds,base[:,:7,:7])
    xym=np.einsum('ij,jk->ik',folds,base[:,:7,8])
    xyc=np.einsum('ij,jk->ik',folds*scale,base[:,:7,7])
    return np.linalg.solve(xtx,(xym-xyc)[...,None])[:,1,0]


def expected(ch,y,sgn):
    # Compute X*T terms in points. Only cross-sample products are required.
    x=y[...,0].mean(2)
    z=y[:,:,0]-y[:,:,1]
    y0,c,m=x.T
    q=[];labels=[]
    for j,k in [(0,'T'),(2,'H'),(1,'M')]:
        early,wt,mut=(z[:,:,j]*sgn[:,None]).T
        observed=(c-y0)*mut
        basis=(m-y0)*wt+(c-m)*early
        np.testing.assert_allclose(observed-basis,(c-y0)*(mut-wt)-(wt-early)*(m-c),atol=1.e-8)
        q.extend([observed,basis])
        labels.extend(['observed_'+k,'expected_'+k])
    raw=np.column_stack([*q,np.ones(len(x))])
    edges=ch.searchsorted(np.arange(1,21))
    values=np.stack([raw[a:b].sum(0) for a,b in zip(edges[:-1],edges[1:])])
    return values


def projected():
    d,lib,v,n,p,c=harmonized()
    chrom=d.chrom.str[3:].astype('i4').values
    x=matrix(d)
    strong,sign=masks(x)['strong']
    depth=n.min((1,2))
    data=[];scores=[];register=defaultdict(dict)
    for screen in SPLITS:
        _,held=age_indices(*map(int,screen))
        ids=held[[0,2,3]]
        groups=raw_sets(d,screen)
        keep=depth>=1
        for background,trainset in [('other',d.background.to_numpy()&~d['gain'+screen].to_numpy()),
                                    ('random',d.background.to_numpy())]:
            trained=trainset&keep
            rates=v[trained][...,0][:,ids[1:].T.ravel(),:]
            assert rates.shape==(int(trained.sum()),4,2)
            for k,col in enumerate(ids[1:].T.ravel()):
                np.testing.assert_array_equal(rates[:,k],v[trained,col,:,0])
            scales,folds=train(x[trained],rates[:,:,0]-rates[:,:,1],chrom[trained])
            for key,s in scales.items():
                for k,h in enumerate(s[0]):
                    scores.append(dict(background=background,method=key,screen=screen,chrom=k+1,value=h,
                                    training=int((trained&(chrom!=k+1)).sum())))
            for group in [*GROUPS,'random_gain','random_non_gain']:
                if group=='random_gain':
                    target=d.background.to_numpy()&d['gain'+screen].to_numpy()
                elif group=='random_non_gain':
                    target=d.background.to_numpy()&~d['gain'+screen].to_numpy()
                else:target=groups[group]
                idx=np.flatnonzero(target&keep)
                sub=idx[strong[idx]]
                for sex in range(2):
                    z=v[idx][:,ids[:,sex]]
                    y=z[:,1:,:,0]
                    gap=y[:,:,0]-y[:,:,1]
                    g=expected(chrom[sub],v[sub][:,ids[:,sex]],sign[sub])
                    for method,s in scales.items():
                        vals={'A_after_scale':weighted_fit(x[idx],gap,chrom[idx],s,folds)}
                        vals['multiplier']=(folds*s)@g[:,-1]/(folds@g[:,-1])
                        for j,k in enumerate(KEYS):
                            nom=folds@g[:,2*j]
                            den=(folds*s)@g[:,2*j+1]
                            diff=(nom-den)/(folds@g[:,-1])
                            vals['residual_'+k]=diff
                            if method=='original':
                                vals['observed_'+k]=nom/(folds@g[:,-1])
                                vals['basis_'+k]=den/(folds@g[:,-1])
                        if method=='original':
                            # For a shared factor on the two gaps this difference
                            # of products of sums is zero on the true profiles.
                            vals['common_T_H']=vals['observed_T']*vals['basis_H']-vals['observed_H']*vals['basis_T']
                        info=dict(screen=screen,group=group,background=background,method=method,sex='FM'[sex],
                                  n=len(idx),strong=len(sub))
                        data.append(dict(**info,**{k:a[0] for k,a in vals.items()}))
                        for k,a in vals.items():register[group,background,method,k][screen,sex]=a
        print('projections',screen,len(data),flush=True)
    checks=read(OUTPUT/'line.tsv.gz')
    result=[]
    for (g,b,m,name),u in register.items():
        assert len(u)==8
        full=np.stack(list(u.values())).mean(0)
        low=t.ppf(.975,18)*np.sqrt(18)*full[1:].std()
        if g in GROUPS and b=='other' and m=='original' and name=='residual_T':
            z=checks.query("group==@g and orientation=='strong' and depth==1 and ordering=='same' and spec=='adult' "
                           "and x=='T_mean' and y=='T_gap' and stat=='det'")
            np.testing.assert_allclose([full[0],full[0]-low,full[0]+low],z[['value','lo','hi']].values[0],atol=1.e-7)
        result.append(dict(group=g,background=b,method=m,stat=name,value=full[0],lo=full[0]-low,hi=full[0]+low))
    out=pd.DataFrame(result)
    write(out,OUTPUT/'scale.tsv',float_format='%.12g')
    write(pd.DataFrame(scores),OUTPUT/'scale_training.tsv',float_format='%.12g')
    write(pd.DataFrame(data),OUTPUT/'scale_tests.tsv',float_format='%.12g')
    print(out.query("background=='other' and group in ['gain','gain_KR','gain_Aclow','random_gain','random_non_gain']").pivot(
            index=['group','method'],columns='stat',values='value').round(3).to_string())


def flexible():
    d,lib,v,n,p,c=harmonized()
    ch=d.chrom.str[3:].astype('i4').values
    criteria=masks(matrix(d))
    store=defaultdict(dict)
    depth0=n.min((1,2))
    emvalid=c.min((1,2))>=1
    support=[]
    for screen,sex,ids in assignments(lib):
        regions=raw_sets(d,screen)
        for group in GROUPS:
            for name in ['all','strong','aligned','opposed']:
                if name in ['aligned','opposed'] and group!='gain':continue
                for m in [1,2,3]:
                    valid=regions[group]&criteria[name][0]&(depth0>=m)&emvalid
                    sub=np.flatnonzero(valid)
                    assert len(sub)>100
                    k=ids[[0,2,3]]
                    a=v[sub][:,k]/100.
                    b=n[sub][:,k]
                    e=p[sub,ids[-1]-8].mean(1)/100.
                    for mode in ['raw','other']+(['corrected'] if m>=2 else []):
                        result=physical(a,b,mode,e)
                        z=weighted(ch[sub],result)
                        store[group,name,m,mode][screen,sex]=z
                        support.append(dict(group=group,method=name,depth=m,mode=mode,sex=sex,screen=screen,n=len(sub),
                                            first=z[0,0],second=z[0,1],delta=z[0,2]))
        print('individual',screen,sex,len(support),flush=True)
    records=[]
    for (group,name,m,mode),series in store.items():
        x=np.stack([series[q,k] for q in SPLITS for k in 'FM']).reshape(2,2,2,20,3)
        q=x.mean((0,1,2))
        w=t.ppf(.975,18)*np.sqrt(18)*q[1:,2].std()
        pairs=x.mean(0)[:,:,:,2]
        records.append(dict(group=group,method=name,depth=m,mode=mode,first=q[0,0],second=q[0,1],delta=q[0,2],
                     lo=q[0,2]-w,hi=q[0,2]+w,
                     **{sex+str(2-i):pairs[i,j,0] for i in [0,1] for j,sex in enumerate('FM')}))
    result=pd.DataFrame(records)
    write(pd.DataFrame(support),OUTPUT/'timing_site_support.tsv')
    write(result,OUTPUT/'timing_site.tsv')
    print(result.query("group in ['gain','gain_KR','gain_Aclow'] and mode!='raw' and method in ['all','strong']").round(3).to_string(index=False))


if __name__=='__main__':
    from argparse import ArgumentParser
    opt=ArgumentParser()
    opt.add_argument('stage',choices=['projected','flexible'])
    task=opt.parse_args()
    synthetic()
    if task.stage=='projected':projected()
    else:flexible()
