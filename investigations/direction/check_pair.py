# investigations/direction/check_pair.py
"""Check the sign, matching and independent nanopore implementation."""
from paired import *


def artificial():
    # Construct sparse cells with unequal sample sizes and different match
    # support after chromosome exclusion. Recount via an explicit table.
    rng=np.random.default_rng(6521)
    n=9300
    chrom=rng.integers(1,20,n)
    word=rng.integers(0,89,n)
    arm=rng.binomial(1,.25,n)
    levels=rng.integers(0,8,n)
    keys=word+4096*levels
    obs=rng.normal(size=(n,len(VALUES)))
    obs[:,2]=obs[:,0]-obs[:,1]
    obs[:,8:11]=np.column_stack([obs[:,2]>0,obs[:,2]<0,obs[:,2]==0])
    obs[:,11:14]=np.arange(89*3).reshape(89,-1)[word]
    obs[::27,0]=obs[::27,1]
    obs[::27,2]=0.
    obs[::27,8:11]=[0,0,1]
    df=pd.DataFrame(obs,columns=VALUES).assign(arm=arm,chrom=chrom,word=word,levels=levels)
    for m in [False,True]:
        calc=pd.DataFrame(stats({},arm,chrom,word,keys,obs,CHROM,m))
        for c in [0,3,14]:
            sub=df[df.chrom.ne(c)].copy()
            occ=sub.groupby(['word','levels','arm']).size().unstack().fillna(0)
            size=sub.groupby(['word','levels','arm']).gap.transform('size')
            target=occ.min(axis=1).rename('target')
            if m:wt=sub.join(target,on=['word','levels']).target/size
            else:wt=pd.Series(1.,index=sub.index)
            for i,tag in enumerate(ARMS[:2]):
                q=sub.arm.eq(i)
                exp=np.average(sub.loc[q,VALUES],axis=0,weights=wt[q])
                rec=calc[(calc.arm==tag)&calc.omit.eq(c)].iloc[0]
                np.testing.assert_allclose(rec[VALUES].to_numpy(float),exp,atol=1e-9)
                np.testing.assert_allclose(rec.mass,wt[q].sum(),atol=1.e-9)
                assert rec.in_matched==(wt[q]>0).sum()
    print('Verified full and held-out site counts, signs and exact cell weights by direct table averaging.')


def compare_nano():
    ref=read(NANO/'orientation_balance.tsv.gz').query("panel=='all'")
    new=read(TAB/'strand_nano.tsv.gz')
    checks=[]
    for t in new[(new.metric=='gap')&new.class_name.ne('shift')].itertuples():
        lookup=t.class_name+'_T'
        g=ref[(ref.method==('unmatched' if t.procedure=='raw' else t.procedure))&
              (ref.metric==lookup)&(ref['sample']==t.animal)&(ref.arm==t.arm)]
        assert len(g)==1
        old=g[['value','lo','hi','split_min','split_max']].values[0]
        present=np.array([t.value,t.lo,t.hi,t.screen_low,t.screen_high])
        np.testing.assert_allclose(old,present,atol=5.e-8,rtol=1.e-8)
        checks.append(dict(animal=t.animal,method=t.procedure,arm=t.arm,feature=t.class_name,
                           new=t.value,prior=old[0],maximum_error=np.max(abs(old-present))))
    z=pd.DataFrame(checks)
    assert len(z)==2*3*(2*4+4*3)
    write(z,TAB/'check_nanopore.tsv')
    print('Agreement with independent estimates for all chromosomes, count',len(z),'max error',z.maximum_error.max())


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('stage',choices=['table','nano'])
    if p.parse_args().stage=='table':artificial()
    else:compare_nano()
