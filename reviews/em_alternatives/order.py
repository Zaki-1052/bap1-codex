# reviews/em_alternatives/order.py
"""Disjoint-pool search for violations of fixed rank and concordant change at the same CpGs."""
from study import np, pd, OUT, write, Study, Table, strata, blocks
from local import neighboring


def discover(s,j,mode):
    keep=[a for a in range(4) if (a!=j if mode=='other_three' else a%2!=j%2)]
    assert j not in keep
    def pooled(x):
        return np.stack([x[:,np.array(keep)+g].sum(1) for g in [0,4]],axis=1)
    y,n=pooled(s.y),pooled(s.n)
    assert np.all((0<=y)&(y<=n))
    return np.divide(100.*y,n,out=np.full(y.shape,np.nan),where=n>0)


def columns(p,i,k,comparison):
    if comparison=='strand':
        return p[i,:,0]-p[i,:,1]  # D in control and mutant
    if comparison=='neighbor':
        return p[i].mean(2)-p[k].mean(2) # intersite means, control and mutant
    if comparison=='changes':
        return p[i,1]-p[i,0] # mutant minus control F and R
    raise KeyError(comparison)


def evaluate(c,discovery,test):
    sign=np.sign(discovery[:,0])[:,None]
    x,y=(test*sign).T
    a,b=(discovery*sign).T
    u=blocks(c,first=x,second=y,product=x*y,first_discovery=a,second_discovery=b,n=np.ones(len(c)))
    assert u['n'].min()>0
    return {k:v/u['n'] for k,v in u.items() if k!='n'}


def main():
    s=Study()
    keys=['group','test','discovery','minimum_pp']
    out=Table('ordering',keys)
    counts=[]
    records={}
    for pair,j,opp,screen in strata():
        test=s.p[:,[j,j+4]]*100
        for mode in ['other_three','opposite_batch']:
            discovery=discover(s,j,mode)
            for group in ['gain','loss']:
                use=s.group(screen,group)
                for kind in ['strand','changes','neighbor']:
                    if kind=='neighbor':
                        l,r=neighboring(s,use)
                        ok=(l<r)&(s.nmin[l]>=3)&(s.nmin[r]>=3)
                        i,k=l[ok],r[ok]
                    else:i=k=np.flatnonzero(use&(s.nmin>=3))
                    a=columns(discovery,i,k,kind)
                    y=columns(test,i,k,kind)
                    assert np.isfinite(a).all() and np.isfinite(y).all()
                    reverse=a.round(9).prod(1)<0
                    for lim in [0,5,10,15,20]:
                        key=(group,kind,mode,lim)
                        pick=reverse&(abs(a).min(1).round(9)>=lim)
                        c=s.chrom[i[pick]]
                        smallest=len(c)-np.bincount(c,minlength=20).max()
                        support=dict(eligible=len(i),selected=len(c),after_omission=smallest,
                                     windows=len(np.unique(s.window[i[pick]])))
                        counts.append(dict(zip(keys,key))|dict(pair=pair,screen=screen,**support))
                        if smallest<50:continue
                        entries=records.setdefault(key,[])
                        entries.append((pair,screen,evaluate(c,a[pick],y[pick]),support))
        print('Selected',pair,screen)
    write(pd.DataFrame(counts),OUT/'ordering_support.tsv')
    for key,data in records.items():
        if len(data)!=8:continue
        for pair,screen,z,support in data:
            out.add(key,pair,screen,z,**support)
    x=out.finish()
    print(x.query("minimum_pp==10 and discovery=='other_three'").round(3).to_string(index=False))
    print(x[x.metric=='product'].round(3).to_string(index=False))


if __name__=='__main__':main()
