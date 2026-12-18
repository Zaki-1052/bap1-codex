# investigations/asymmetry/direction.py
"""Measure whether the direction of a molecular change within a region generalizes to other assays."""
from effects import *
from scipy.stats import t as student
from scipy.stats import rankdata

RESAMPLE=np.random.default_rng(312974).multinomial(len(AUTO),np.ones(len(AUTO))/len(AUTO),size=2000)
RINDEX={k:i for i,k in enumerate(AUTO)}

def boot_mean(x,c):
    x=np.asarray(x,dtype=float)
    if x.ndim==1:x=x[:,None]
    s=np.array([np.bincount(c,weights=u,minlength=len(AUTO)) for u in x.T]).T
    n=np.bincount(c,minlength=len(AUTO))
    denom=RESAMPLE@n
    assert denom.min()>0
    return np.quantile((RESAMPLE@s)/denom[:,None],[.025,.975],axis=0)

def correlation(a,b):
    a=np.asarray(a,dtype=float)
    b=np.asarray(b,dtype=float)
    a=a-a.mean()
    b=b-b.mean()
    return (a@b)/np.sqrt((a@a)*(b@b))

def compare(ref,b,d):
    obj=MARKS+MOD
    u=d[[f'{k}_A' for k in obj]+[f'{k}_B' for k in obj]+obj].to_numpy(dtype=float)
    rho=np.corrcoef(u,rowvar=False)
    rr=np.corrcoef(rankdata(u,axis=0),rowvar=False)
    n=len(obj)
    c=d.chrom.map(RINDEX).to_numpy()
    for j,k in enumerate(obj):
        row=dict(reference=ref,band=b,n=len(d),assay=k,split_r=rho[j,j+n],split_rank=rr[j,j+n],
                 full_sd=u[:,j+2*n].std(),half_A_sd=u[:,j].std(),half_B_sd=u[:,j+n].std(),
                 half_diff_mean=(u[:,j]-u[:,j+n]).mean())
        for i,other in enumerate(obj):
            row['r_'+other]=rho[j+2*n,i+2*n]
            row['rank_'+other]=rr[j+2*n,i+2*n]
            row['AB_'+other]=rho[j,i+n]
            row['BA_'+other]=rho[j+n,i]
        yield row

def dose(y):
    # Positive sign means a greater change on the selected arm. Within each locus the DNA level itself can differ.
    assert y.shape==(8,)
    b=y[4:]-y[:4]
    lo,hi=b.mean()+np.array([-1,1])*student.ppf(.975,3)*b.std(ddof=1)/2
    return dict(effect=b.mean(),low=lo,high=hi,B1=b[::2].mean(),B2=b[1::2].mean(),
                min4=b.min(),max4=b.max(),**{f'y{j}':z for j,z in enumerate(y)})

def orient(d,ref,b,pop,selector,score,hold,frac=.2):
    hit=np.abs(score)
    threshold=np.quantile(hit,1-frac)
    take=(hit>=threshold)&(hit>0)
    assert take.sum()>50
    sgn=np.sign(score[take])
    r=d[take]
    c=r.chrom.map(RINDEX).to_numpy()
    metrics=dict(reference=ref,band=b,population=pop,selector=selector,frac=frac,threshold=threshold,
                 N=len(score),n=len(r),right=int((sgn>0).sum()),score=np.mean(hit[take]),chrom=r.chrom.nunique())
    cols=list(dict.fromkeys(([hold] if hold else [])+MAIN+MOD))
    ys=r[cols].to_numpy(float)*sgn[:,None]
    intervals=boot_mean(ys,c)
    for k in MAIN:
        metrics[k]=ys[:,cols.index(k)].mean()
    if hold:
        more=ys[:,0]
        metrics.update(dict(held_mean=more.mean(),held_lo=intervals[0,0],held_hi=intervals[1,0],
                            held_pos=int((more>0).sum()),held_neg=int((more<0).sum())))
    for k in MOD:
        j=cols.index(k)
        outcome=ys[:,j]
        y=(r[[f'{k}_y{i}' for i in range(8)]].to_numpy(float)*sgn[:,None]).mean(axis=0)
        obs=dose(y)
        assert np.isclose(obs['effect'],outcome.mean(),atol=2.e-6)
        row=dict(**metrics,outcome=k,**obs,chrlo=intervals[0,j],chrhi=intervals[1,j],median=np.median(outcome),
                 pos=int((outcome>1.e-5).sum()),neg=int((outcome< -1.e-5).sum()),
                 early=np.mean(r['e_'+k].to_numpy(float)*sgn),
                 broad=np.mean(r[k+'_broad'].to_numpy(float)),
                 oriented_ctrl=np.mean(r[k+'_ctrl'].to_numpy(float)*sgn))
        yield row

def separated(d,b):
    # Deterministically keep nonoverlapping outer spans, without using outcomes.
    from extract import BANDS
    gap=BANDS[b][1]*2+1
    ok=np.zeros(len(d),bool)
    for c,idx in d.groupby('chrom',sort=False).indices.items():
        prev=-gap
        loc=d.center.values
        for i in idx[np.argsort(loc[idx])]:
            if loc[i]-prev>=gap:ok[i]=True;prev=loc[i]
    return ok

def score_sets(d,ref,b):
    variants={'all':np.ones(len(d),bool)}
    if ref=='lineage':
        variants['disjoint']=separated(d,b)
        variants['CG5']=(d.ncg_L>=5)&(d.ncg_R>=5)
        variants['high_signal']=(d.atac_min>=1)&(d.ac_min>=1)&(d.ub_min>=.5)
        variants['symmetric_P12']=(np.abs(d.e_sum_ctrl)<=10)&(np.abs(d.e_hmc_ctrl)<=5)
    for pop,flag in variants.items():
        if flag.sum()<500:
            print('too few for separately oriented estimates',ref,b,pop,int(flag.sum()))
            continue
        r=d.loc[flag]
        for k in MAIN:
            for split,hold in [('A','B'),('B','A')]:
                name=k+'_'+split
                yield from orient(r,ref,b,pop,name,r[name].to_numpy(float),k+'_'+hold)
                if pop=='all' and ref=='lineage':
                    for method in ['_linear','_pc1']:
                        key=name+method
                        yield from orient(r,ref,b,pop,key,r[key].to_numpy(float),k+'_'+hold+method)
                    yield from orient(r,ref,b,pop,name,r[name].to_numpy(float),k+'_'+hold,1.)
            if pop=='all':
                yield from orient(r,ref,b,pop,k,r[k].to_numpy(float),None)
                placebo=(r[k+'_A']-r[k+'_B']).to_numpy(float)
                yield from orient(r,ref,b,pop,k+'_split_difference',placebo,None)
        if pop=='all' and ref=='lineage':
            for k in ['me3','k36me2','k36me3','z','zac','zub','ring']:
                for a,h in [('A','B'),('B','A')]:
                    yield from orient(r,ref,b,pop,k+'_'+a,r[k+'_'+a].to_numpy(float),k+'_'+h)

def main():
    rel=[]
    orientall=[]
    for ref in ['lineage','atac','ub']:
        for b in range(len(BANDS)):
            d=load(ref,b)
            rel.extend(compare(ref,b,d))
            orientall.extend(score_sets(d,ref,b))
            z=pd.DataFrame(rel).query('reference==@ref and band==@b')
            print(ref,b,len(d),flush=True)
            print(z[['assay','split_r','r_mc','r_hmc','r_sum']].round(3).to_string(index=False),flush=True)
    write(pd.DataFrame(rel),TAB/'panel.tsv')
    write(pd.DataFrame(orientall),TAB/'oriented.tsv.gz')

if __name__=='__main__':main()
