# investigations/gene_contacts/code/scale_strata.py
"""Local contrast distributions across gene ranks using two normal H3K27ac references."""
from itertools import product
import numpy as np
import pandas as pd
from scale_change import materials,profile,summary_samples,decomposition,MARKS
from strength import interval,student
from inputs import TARGET,TRACK,save,read

SOURCES=['ac20','P21ratio']

def groups(x,idx,wt):
    return np.stack([np.bincount(idx,weights=y*wt) for y in x.T],axis=1)


def build():
    t,c,info=materials()
    genes,i,n=np.unique(t.gene,return_inverse=True,return_counts=True)
    ng=len(genes)
    gc=t.drop_duplicates('gene').set_index('gene').loc[genes].cc.to_numpy()
    assert np.array_equal(gc[i],t.cc)
    panel=pd.DataFrame({'gene':genes,'cc':gc,'bins':n})
    for a in SOURCES:
        mean=groups(t[[a]].to_numpy(),i,1/n[i])[:,0]
        rank=mean.argsort(kind='stable').argsort(kind='stable')
        # Preserve the floor(n/5) tails at each end. Internal cuts are rounded to nearest.
        q=np.searchsorted(np.array([ng//5,round(ng*.4),round(ng*.6),ng-ng//5]),rank,'right')+1
        assert (q==1).sum()==(q==5).sum()==584
        panel[a]=mean;panel[a+'_q']=q
    return t,c,info,genes,i,n,gc,panel


def stats(x,chrom):
    y=x.mean()
    total=np.bincount(chrom,weights=x,minlength=20)[1:]
    n=np.bincount(chrom,minlength=20)[1:]
    assert (n>0).all()
    return interval(np.r_[y,(x.sum()-total)/(len(x)-n)])


def quantify(panel,x,labels,chem,scope,store):
    ids=np.flatnonzero(scope)
    group=panel.iloc[ids]
    means=x[ids].mean(axis=0)
    vals=summary_samples(means)
    young=x[ids,4:8].mean(1)-x[ids,:4].mean(1)
    d=x[ids,12:]-x[ids,8:12]
    old=d.mean(1)
    b1=d[:,::2].mean(1);b2=d[:,1::2].mean(1)
    for key,r in [('P12',young),('adult',old),('interaction',old-young)]:
        effect,lo,hi=stats(r,group.cc.to_numpy())
        value,var,df=vals[key]
        assert np.isclose(value,effect)
        half=student.ppf(.975,df)*np.sqrt(var)
        fields=dict(**labels,mark=chem,stage=key,genes=len(group),bins=int(group.bins.sum()),
                    mean=effect,lo=lo,hi=hi,pool_lo=value-half,pool_hi=value+half,
                    median=np.median(r),positive=(r>0).sum(),negative=(r<0).sum(),
                    above_1=(r>1.).sum(),below_minus_1=(r< -1.).sum())
        if key=='adult':
            fields.update(both_pos=((b1>0)&(b2>0)).sum(),both_neg=((b1<0)&(b2<0)).sum(),
                          **dict(zip(['F1','F2','M1','M2'],d.mean(0),strict=True)))
        store.append(fields)


def calculate():
    t,c,info,genes,i,n,gc,panel=build()
    summary=[];genes_table=[];separation=[]
    for local,method in product(SOURCES,['equal','per_CG']):
        tails=profile(t,local,False)
        high,low=[tails['within',tag]*len(genes) for tag in ['high','low']]
        for w in [high,low]:
            np.testing.assert_allclose(np.bincount(i,weights=w),1.)
            if method=='per_CG':
                w*=t.n.to_numpy()
                w/=np.bincount(i,weights=w)[i]
        # Per-CG gives each measured CG the same weight *within each tail and gene*.
        w=high-low
        store={};signals={}
        for u,x in c.items():
            a=groups(x,i,w)
            signals[u]=a
            b=a[:,12:]-a[:,8:12]
            store[u]=b.mean(1)
            store[u+'_b1']=b[:,::2].mean(1)
            store[u+'_b2']=b[:,1::2].mean(1)
            store[u+'_P12']=a[:,4:8].mean(1)-a[:,:4].mean(1)
            store[u+'_high']=(groups(x[:,12:]-x[:,8:12],i,high)).mean(1)
            store[u+'_low']=(groups(x[:,12:]-x[:,8:12],i,low)).mean(1)
        parts=groups(decomposition(c)['adult'],i,w)
        store['amount']=parts[:,0];store['composition']=parts[:,1]
        np.testing.assert_allclose(store['amount']+store['composition'],store['H'],atol=1e-10)
        for k in ['ac20','P21ratio','c_adult_ac','d_adult_ac','d_adult_ub','d_adult_atac','RNA_diff']:
            store['local_'+k]=groups(t[[k]].to_numpy(),i,w)[:,0]
        combined=panel.assign(**store,local=local,mass=method)
        genes_table.append(combined)
        for between in SOURCES:
            q=panel[between+'_q'].to_numpy()
            for jj in range(6):
                keep=(q==jj) if jj else np.ones(len(q),bool)
                tags=dict(gene_rank=between,local=local,mass=method,fifth=jj)
                for u,a in signals.items():
                    quantify(panel,a,tags,u,keep,summary)
                part=combined.loc[keep]
                factors=['amount','composition','H_high','H_low','T_high','T_low','F_high','F_low',
                         *[k for k in part if k.startswith('local_')]]
                separation.append({**tags,'genes':len(part),**part[factors].mean().to_dict()})
    q=pd.DataFrame(summary)
    a=pd.DataFrame(separation)
    gs=pd.concat(genes_table,ignore_index=True)
    save(gs,'scale_genes.parquet')
    save(a,'scale_fifths_terms.tsv')
    save(q,'scale_fifths.tsv')
    print(q.query("mark=='H' and stage=='adult' and mass=='equal'").round(4).to_string(index=False))
    print(a.query("mass=='equal' and gene_rank==local").round(4).to_string(index=False))
    print(q.query("mark=='H' and stage=='adult' and mass=='per_CG' and fifth==0").round(4).to_string(index=False))
    # The weighted tail differences must reproduce the earlier numerical results.
    prior=read(TARGET/'scale_change.tsv')
    for k,m in product(SOURCES,MARKS):
        obs=q.query("mark==@m and stage=='adult' and mass=='equal' and fifth==0 and gene_rank==local and local==@k")
        prev=prior.query("scope=='all' and reference==@k and scale=='within' and statistic=='contrast' and mark==@m and stage=='adult'")
        np.testing.assert_allclose(obs['mean'].item(),prev.estimate.item(),atol=1e-11)
    print('All full-population contrasts reproduced.')

if __name__=='__main__':
    calculate()
