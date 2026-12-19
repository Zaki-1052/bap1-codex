# investigations/sequence/verify_pairs.py
"""Independent pair enumeration, exact nulls and actual source orientation checks."""
from pairs import *
from itertools import product


def brute(x,score,region):
    found=[]
    for k in np.unique(region):
        ids=np.flatnonzero(region==k)
        high=[i for i in ids if score[i]>=LIMIT]
        low=[i for i in ids if score[i]<=-LIMIT]
        if not high or not low:continue
        sums=[]
        for i,j,l in product(high,low,[0,1]):
            a=x[i,:,l,:];b=x[j,:,1-l,:]
            d={}
            for u,t in enumerate(FORMS):
                d['factor_'+t+'_p']=a[1,u]*b[0,u];d['factor_'+t+'_q']=b[1,u]*a[0,u]
                for w,o in zip(['h0','h1','l0','l1'],[a[0,u],a[1,u],b[0,u],b[1,u]]):
                    d[t+'_'+w]=o
            for code in PAIRS:
                u,v=map(FORMS.index,code)
                d['odds_'+code+'_p']=a[1,u]*a[0,v]*b[1,v]*b[0,u]
                d['odds_'+code+'_q']=a[1,v]*a[0,u]*b[1,u]*b[0,v]
                for time,name in enumerate(['base','end']):
                    d[name+'_'+code+'_p']=a[time,u]*b[time,v]
                    d[name+'_'+code+'_q']=a[time,v]*b[time,u]
            sums.append(d)
        found.append(pd.DataFrame(sums).mean().to_dict()|{'index':k})
    return pd.DataFrame(found).set_index('index')


def compare(x,score,region):
    ids,parts,n=group_index(score,region)
    a=variables(x)
    high,low=class_average(a,parts)
    main=pd.DataFrame(per_window(high,low),index=ids)
    alt=brute(x,score,region)
    pd.testing.assert_frame_equal(main.sort_index(axis=1),alt.sort_index(axis=1),check_names=False,rtol=1.e-9,atol=1.e-10)
    return main


def nulls():
    rng=np.random.default_rng(836417)
    region=np.repeat(np.arange(93),rng.integers(5,20,size=93))
    score=rng.normal(size=len(region))
    cond=rng.dirichlet([2,.7,1],size=len(region))
    ratio=np.exp(rng.normal(size=(93,3)))[region]
    end=ratio*cond
    end/=end.sum(1)[:,None]
    v=np.stack([cond,end],axis=1)
    z=np.column_stack([v[:,:,1:].sum(-1).reshape(-1),v.reshape(-1,3)]).reshape(len(v),2,4)
    m=compare(np.repeat(z[:,:,None,:],2,axis=2),score,region)
    # Each state-specific multiplier is shared by a window. Aggregating M & H
    # can still produce a violation for T unless their multipliers agree.
    for code in ['MU','HU','HM']:
        np.testing.assert_allclose(m['odds_'+code+'_p'],m['odds_'+code+'_q'],atol=1.e-12)
    assert np.max(np.abs(m.odds_TU_p-m.odds_TU_q))>.002
    ratio[:,2]=ratio[:,1]
    end=cond*ratio;end/=end.sum(1)[:,None]
    v=np.stack([cond,end],axis=1)
    z=np.column_stack([v[:,:,1:].sum(-1).reshape(-1),v.reshape(-1,3)]).reshape(len(v),2,4)
    m=compare(np.repeat(z[:,:,None,:],2,axis=2),score,region)
    np.testing.assert_allclose(m.odds_TU_p,m.odds_TU_q,atol=1.e-12)
    delta=m.T_h1-m.T_l1-m.T_h0+m.T_l0
    assert np.abs(delta).max()>.02
    print('exact null for fixed odds, max absolute response gap',np.abs(delta).max())
    x=rng.dirichlet([2,.8,1],size=(len(region),2,2))
    m=compare(np.concatenate([x[:,:,:,1:].sum(-1,keepdims=True),x],axis=-1),score,region)
    print('nonidentical observations',m.shape,'brute-force agreement')


def real():
    x,sets,pos,sub,reg,code,shift,other=prepare('chr19',regions())
    y=laboratory(pos,sub,'chr19')
    state=design(y)
    words,rev,p,_=pref.load()
    rng=np.random.default_rng(625185)
    sample=rng.choice(len(x),35,replace=False)
    mask=np.isin(reg,sample)
    score=p[0,code[mask],0]
    for key in ['00','11','12','batch','21','22']:
        trial=lab_pair(state[mask],key)
        lookup={'00':[[0,1],[2,3]],'batch':[[0,2],[1,3]],'1':[[1],[3]],'2':[[0],[2]]}
        for j in range(4):
            k=key if key in ['00','batch'] else key[j//2]
            for a,offsets in enumerate(lookup[k]):
                z=y[mask].reshape(mask.sum(),16,5)[:,4*j+np.array(offsets),:]
                np.testing.assert_allclose(z[:,:,:3].mean(1)/100.,trial[:,j,a][:,[0,2,3]],atol=1.e-12)
        out=compare(trial[:,[2,3]],score,reg[mask])
        print(key,'source agreement',len(out))
    inside=np.flatnonzero(sets['loss','11'])
    for i in inside[:25]:
        row=reg==i
        assert np.all((pos[sub[row]]>=x.start.iloc[i])&(pos[sub[row]]<x.start.iloc[i]+500))
        cut=y[row,::5].mean(0)
        assert (cut[8]+cut[10]-cut[0]-cut[2])/2<=-20.+1e-5


if __name__=='__main__':
    nulls();real()
