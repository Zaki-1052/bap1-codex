# investigations/polycomb/code/pif_spread.py
"""Assess the distribution of site effects beyond aggregate contact changes."""
from pif_test import *
from itertools import combinations

def assignments_permutation(y):
    # Enumerate all 20 allocations, preserving the entire map within a library.
    indices=np.array(list(combinations(range(6),3)))
    left=y[:,indices]
    v=2*(left.mean(axis=2)-y.mean(axis=1)[:,None])
    assert np.array_equal(indices[-1],[3,4,5])
    np.testing.assert_allclose(v[:,-1],aggregate(y),rtol=1e-8,atol=1e-8)
    return v

def main():
    d,measure=load('all')
    y=measure['ice'][:,0]
    rows=[];traces=[]
    for panel,p in d.groupby('panel'):
        for score in ['ac_d','me3_d']:
            i,j=assignments(p,score)
            if score=='ac_d':i,j=j,i
            a=d.loc[i].reset_index(drop=True)
            b=d.loc[j].reset_index(drop=True)
            raw=np.log2(y[i]+1)-np.log2(y[j]+1)
            assert np.isfinite(raw).all()
            tag=a[['scope','cluster','chrom','key','id','ac_d','me3_d']].copy()
            tag['other_key']=b.key
            tag['other_id']=b.id
            tag['panel']=panel
            tag['score']=score
            for k,age in enumerate(AGES):
                z=raw[:,k,:]
                v=assignments_permutation(z)
                tag[age]=aggregate(z)
                tag[age+'_lower']=z[:,3:].max(axis=1)<z[:,:3].min(axis=1)
                tag[age+'_higher']=z[:,3:].min(axis=1)>z[:,:3].max(axis=1)
                for scope in ['all','training','holdout']:
                    for mode in ['all','extreme']:
                        keep=np.ones(len(a),bool)
                        if scope!='all':keep&=a.scope.eq(scope)
                        if mode=='extreme':
                            keep&=a.me3_d.gt(1) if score=='me3_d' else a.ac_d.lt(-.5)
                        v1=v[keep]
                        values=v1[:,-1]
                        means=v1.mean(axis=0)
                        frac=(v1<0).mean(axis=0)
                        center=means[-1]
                        lower=tag[age+'_lower'].to_numpy()[keep].sum()
                        higher=tag[age+'_higher'].to_numpy()[keep].sum()
                        rows.append([panel,score,age,scope,mode,len(values),a.id[keep].nunique(),center,
                            *np.quantile(values,[.1,.25,.5,.75,.9]),int((values<0).sum()),int((values>0).sum()),int((values<-.25).sum()),
                            int((values>.25).sum()),lower,higher,(np.abs(means)>=abs(center)-1e-10).sum(),
                            (np.abs(frac-.5)>=abs(frac[-1]-.5)-1e-10).sum(),len(means)])
            traces.append(tag)
    r=pd.DataFrame(rows,columns=['panel','score','age','scope','selection','n','n_sites','mean','p10','p25','median','p75','p90',
           'lower','higher','below_m025','above_p025','all_mut_below','all_mut_higher','perm_mean_extreme','perm_sign_extreme','n_assignments'])
    write(r,TAB/'pif_variation.tsv')
    write(pd.concat(traces,ignore_index=True),TAB/'pif_variation_sites.tsv.gz')
    print(r.query("age=='adult' and scope=='all'").round(4).to_string(index=False))
if __name__=='__main__':main()
