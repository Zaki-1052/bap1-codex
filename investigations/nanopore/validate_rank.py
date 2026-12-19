# investigations/nanopore/validate_rank.py
"""Raw chromosome check and direct 4-by-4 determinants under alternative fold assignments."""
from itertools import permutations
from time import monotonic
from data import np,pd,read,write,TAB,KEEP,AUTO,verify,profiles,MOUSE_NAMES
from design import read_chrom
from regions import SPLITS
import rank_check


def source_check():
    c='chr14'
    d=read_chrom(c)
    raw=d['raw'].astype('f8')
    observed=(raw[:,:,:,:3].sum(3).min(axis=(1,2))>=5)
    sizes=pd.Series(observed.astype('i4')).groupby(d['region']).transform('sum').values
    idx=observed&(sizes>=2)
    classes=np.column_stack([d['groups'][arm,k][d['region']] for k in SPLITS for arm in ['gain','loss']])
    not_tail=~classes.any(1)
    with np.load(KEEP/'rank'/f'{c}.npz') as z:prior=z['summary']
    maximum=0.
    for m in range(2):
        target=raw[:,2*m]+raw[:,2*m+1]
        other=raw[:,2-2*m]+raw[:,3-2*m]
        ref=other[:,:,:3]
        den=ref.sum(2)
        h=np.divide(ref[:,:,0],den,where=den>0,out=np.zeros_like(den))
        # Use exactly the stated fraction at inclusive boundaries, avoiding loss of precision in 1−C/D.
        u=np.divide(ref[:,:,:2].sum(2),den,where=den>0,out=np.zeros_like(den))
        t=u.mean(1)
        mean=h.mean(1)
        gap=h[:,0]-h[:,1]
        quiet=(t<=.2)&not_tail
        methyl=(t>=.8)&(mean<=.05)&not_tail
        rich=(mean>=.15)&not_tail&~quiet&~methyl
        allclasses=np.column_stack([quiet,methyl,rich&(gap<=-.1),rich&(gap>=.1),classes])
        features=[np.ones(idx.sum())]
        for denom in [target.sum(2),target[:,:,:3].sum(2)]:
            h=target[idx,:,0]/denom[idx]
            t=(target[idx,:,0]+target[idx,:,1])/denom[idx]
            features.extend([t.mean(1),h.mean(1),h[:,0]-h[:,1],t[:,0]-t[:,1]])
        x=pd.DataFrame(np.column_stack(features))
        words=d['words'][idx]
        for i,mask in enumerate(allclasses[idx].T):
            tab=x[mask].groupby(words[mask]).sum().reindex(range(4096),fill_value=0)
            diff=np.abs(tab.values-prior[m,0,i]).max()
            assert diff<1.e-8
            maximum=max(maximum,diff)
    print('chr14 independently reconstructed, maximum aggregate error',maximum,flush=True)


def direct(sums,preference,roles,minimum):
    # Select one 8-mer class, orienting only the final statistic. Reverse complement labels remain separate.
    word,side=preference
    values=sums[:,:,word]
    n=values[:,:,:,0]
    rates=np.divide(values[:,:,:,1:5],n[:,:,:,None],out=np.zeros_like(values[:,:,:,1:5]),where=n[:,:,:,None]>0)
    groups=[]
    valid=np.ones((len(roles),len(word)),bool)
    for j in range(4):
        groups.append(rates[roles[:,j],j])
        valid&=n[roles[:,j],j]>=minimum
    reference=np.stack([groups[j]-groups[0] for j in [1,2,3]],axis=2)
    den=np.linalg.det(reference[:,:,:,:3])
    for k,split in enumerate(SPLITS):
        g=roles[:,4]
        weight=np.where(valid,np.minimum(n[g,4+2*k],n[g,5+2*k]),0)
        delta=rates[g,4+2*k]-rates[g,5+2*k]
        full=np.concatenate([reference,delta[:,:,None]],axis=2)
        top=np.linalg.det(full)
        num=(weight*side[None,:]*top).sum()
        base=(weight*den).sum()
        assert base>0 and num>0
        yield dict(split=split,mass=weight.sum()/len(roles),contexts=(weight.sum(0)>0).sum(),
                   numerator=num/weight.sum(),denominator=base/weight.sum(),residual=100.*num/base)


def main():
    source_check()
    z=profiles()[2]
    forward=z[-2]-z[-1]
    a,t=forward[:,0],forward[:,2]
    rows=[]
    prior=read(TAB/'rank_omissions.tsv.gz',dtype={'split':str})
    prior=prior[(prior.omit==0)&(prior.threshold==5)&prior.base.eq('reported')].set_index(['sample','group','split'])
    data=[]
    for c in AUTO:
        path=verify(KEEP/'rank'/f'{c}.npz',TAB/'rank_files.tsv','chrom',value=c)
        with np.load(path) as f:data.append(f['summary'][:,0,:,:,:5])
    raw=np.stack(data)
    all_roles=np.array(list(permutations(range(5))))
    rng=np.random.default_rng(373154)
    groups=np.arange(19)%5
    for rule,fold in [('original',groups),('random1',rng.permutation(groups)),('random2',rng.permutation(groups))]:
        t0=monotonic()
        for m,sample in enumerate(MOUSE_NAMES):
            sums=np.stack([raw[fold==j,m].sum(0) for j in range(5)])
            for cls,sign in [('both',1),('opposed',-1)]:
                idx=np.flatnonzero((abs(a)>=1)&(np.sign(a)*t*sign>=.5))
                test=(idx,np.sign(a[idx]))
                configs=[(all_roles,5),(all_roles,20)]
                if rule=='original':configs.append((rank_check.ROLES,5))
                for roles,cut in configs:
                    for row in direct(sums,test,roles,cut):
                        if len(roles)==10:
                            published=prior.loc[(sample,cls,row['split'])]
                            for key in ['numerator','denominator','residual']:
                                np.testing.assert_allclose(row[key],published[key],atol=1.e-9)
                        rows.append(dict(folds=rule,sample=sample,group=cls,minimum=cut,n_orders=len(roles),**row))
        print(rule,len(rows),round(monotonic()-t0,1),'seconds',flush=True)
    table=pd.DataFrame(rows)
    write(table,TAB/'validate_rank.tsv',float_format='%.10g')
    print(table.groupby(['group','folds','minimum','n_orders'])[['mass','contexts','residual']].mean().round(3).to_string())


if __name__=='__main__':main()
