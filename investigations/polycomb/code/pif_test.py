# investigations/polycomb/code/pif_test.py
"""Test contact loss at the partner with higher adult H3K27me3 change within each P7 promoter bin."""
from pif_frames import *
from zic_contacts import contrast
import statsmodels.api as sm
import argparse

COLUMNS_PAIR=['control','mutant','effect','low','high','gt','lt','se','rank_p']
F=['oe','central','bg_same','bg_bait','bg_partner','coverage']
SCORES=['me3_d','me3_a_d','me3_b_d','ac_d','ub_d','atac_d','k36me2_d','e_me3_d','ring_d']
def load(scope):
    scopes=list(SCOPE) if scope=='all' else [scope]
    x=pd.read_parquet(PUB/'sites.parquet',use_threads=False)
    d=x[x.scope.isin(scopes)].copy().reset_index(drop=True)
    assert not d.chrom.eq('chr9').any()
    c=pd.concat([pd.read_parquet(PUB/f'lab_contacts_{k}.parquet',use_threads=False) for k in scopes],ignore_index=True)
    assert not c.duplicated(['key','age','method','sample']).any()
    assert set(c.key)==set(d.key)
    # One dense array per contact definition. Keys are physical bin pairs, repeated across panels only.
    all_data={}
    for method in METHODS:
        z=c[c.method.eq(method)].set_index(['key','age','sample'])[F].unstack(['age','sample'])
        columns=pd.MultiIndex.from_product([F,AGES,SAMPLES])
        y=z.reindex(index=d.key,columns=columns).to_numpy()
        assert np.isfinite(y).all()
        all_data[method]=y.reshape((len(d),len(F),2,6))
    return d,all_data

def age_effects(y):
    assert y.shape==(2,6)
    estimates=dict(zip(AGES,[contrast(t) for t in y]))
    names=['early_'+k for k in COLUMNS_PAIR]+['adult_'+k for k in COLUMNS_PAIR]
    values=dict(zip(names,sum(estimates.values(),[])))
    diff=values['adult_effect']-values['early_effect']
    v=y.reshape(4,3).var(axis=1,ddof=1)/3
    w=st.t.ppf(.975,v.sum()**2/(v**2/2).sum())*np.sqrt(v.sum()) if v.sum()>0 else np.nan
    values.update(difference=diff,difference_low=diff-w,difference_high=diff+w)
    return values

def jack(values,center):
    n=len(values)
    v=np.array(values)
    sd=np.sqrt((n-1)/n*((v-v.mean(axis=0))**2).sum(axis=0))
    width=sd*st.t.ppf(.975,n-1)
    lo=center-width;hi=center+width
    return dict(jack_low=lo[0],jack_high=hi[0],jack_adult_low=lo[1],jack_adult_high=hi[1],
                jack_min=v[:,1].min(),jack_max=v[:,1].max(),jack_sd=sd[1])

def aggregate(y):
    return y[...,3:].mean(axis=-1)-y[...,:3].mean(axis=-1)

def assignments(q,score):
    # Sites with tied extrema contribute only when the high–low contrast is defined.
    d=q.sort_values(['cluster',score,'partner'])
    p=d.drop_duplicates('cluster',keep='last')
    r=d.drop_duplicates('cluster',keep='first')
    assert np.array_equal(p.cluster,r.cluster)
    keep=p[score].to_numpy()>r[score].to_numpy()
    i=p.index.to_numpy()[keep];j=r.index.to_numpy()[keep]
    assert len(i)==len(j) and not np.intersect1d(i,j).size
    assert (abs(q.partner.loc[i].to_numpy()-q.partner.loc[j].to_numpy())>=3).all()
    return i,j

def transform(x,y):
    # x and y contain high and low partners for each promoter, averaged equally across promoters.
    ratio=np.log2(x.mean(axis=0)/y.mean(axis=0))
    assert np.isfinite(ratio).all()
    out=dict(zip(F,ratio))
    for key in ['same','bait','partner']:
        out['relative_'+key]=out['oe']-out['bg_'+key]
    out['avg_log']=np.log2(x[:,0]+1).mean(axis=0)-np.log2(y[:,0]+1).mean(axis=0)
    return out

def pair_tests(d,maps):
    responses=[];check=[];reps=[];trace=[]
    for panel,q in d.groupby('panel'):
        for score in SCORES:
            i,j=assignments(q,score)
            chrom=d.chrom.to_numpy()[i]
            levels=np.unique(chrom)
            anc=dict(panel=panel,score=score,n=len(i),nhigh=d.id.loc[i].nunique(),nlow=d.id.loc[j].nunique(),nchrom=len(levels))
            for k in ['distance','active','me3_c','me3_d','me3_a_d','me3_b_d','ac_c','ac_d','ub_d','atac_d','k36me2_d','ring_d','sum_d','e_me3_d']:
                x,y=d.loc[i,k].to_numpy(float),d.loc[j,k].to_numpy(float)
                valid=np.isfinite(x+y)
                check.append(dict(**anc,feature=k,valid=valid.sum(),high=x[valid].mean(),low=y[valid].mean(),
                    high_gt=int((x>y).sum()),low_gt=int((x<y).sum()),difference=(x[valid]-y[valid]).mean()))
            a=d.loc[i,['cluster','key','id']].reset_index(drop=True)
            b=d.loc[j,['key','id']].reset_index(drop=True).add_prefix('low_')
            trace.append(pd.concat([a,b],axis=1).assign(panel=panel,score=score))
            for method in METHODS if score.startswith('me3_') else ['ice']:
                h=maps[method][i];l=maps[method][j]
                v=transform(h,l)
                block={k:[] for k in v}
                for c in levels:
                    part=transform(h[chrom!=c],l[chrom!=c])
                    for name,z in part.items():block[name].append(aggregate(z))
                for name,z in v.items():
                    eq=dict(**anc,method=method,readout=name)
                    responses.append(dict(**eq,**age_effects(z),**jack(block[name],aggregate(z))))
                    if name in F:
                        t=F.index(name)
                        p=h[:,t].mean(axis=0);r=l[:,t].mean(axis=0)
                        for u,age in enumerate(AGES):
                            for k,sample in enumerate(SAMPLES):
                                reps.append(dict(**eq,age=age,sample=sample,high=p[u,k],low=r[u,k],log_ratio=z[u,k]))
    return pd.DataFrame(responses),pd.DataFrame(check),pd.DataFrame(reps),pd.concat(trace,ignore_index=True)

def features(q):
    z=q[['me3_d','me3_c','e_me3_c','ub_c','ub_d','ac_c','ac_d','atac_c','atac_d','pc_c','pc_d','k36me2_c','k36me2_d','k36me3_d','e_me3_d','ring_d','sum_c','sum_d','hmc_d']].astype(float).copy()
    z['lndist']=np.log2(q.distance/100000.)
    z['distance2']=z.lndist**2
    z['right']=q.right.astype(float)
    z['gcproxy']=np.log2(1+q.nref)
    z['ltss']=np.log2(1+q.distance_tss)
    z['lwid']=np.log2(q.pif_end-q.pif_start)
    z['accessibility']=np.log2(1+q.accessibility)
    return z

def residualize(X,ids):
    # Subtract promoter means and give each physical promoter a total weight of one.
    n=np.bincount(ids)
    sums=np.zeros((len(n),X.shape[1]))
    np.add.at(sums,ids,X)
    return (X-sums[ids]/n[ids,None])/np.sqrt(n[ids,None])

def joint(d,maps):
    rows=[]
    for panel,q in d.groupby('panel'):
        x=features(q)
        pos=['lndist','distance2','right','gcproxy','ltss','lwid']+(['accessibility'] if panel=='P7' else [])
        state=pos+['me3_c','e_me3_c','ub_c','ac_c','atac_c']
        shift=state+['ub_d','ac_d']
        extra=shift+['atac_d','pc_c','pc_d','k36me2_c','k36me2_d','k36me3_d','e_me3_d']
        models={'alone':[],'location':pos,'baseline':state,'plus_activity':shift,'expanded':extra,
                'plus_ring_dna':extra+['ring_d','sum_c','sum_d','hmc_d']}
        for model,cols in models.items():
            selected=x[['me3_d',*cols]].dropna()
            sizes=q.cluster.loc[selected.index]
            z=selected[sizes.groupby(sizes).transform('size')>=2]
            i=z.index.to_numpy()
            c=d.chrom.to_numpy()[i]
            ids=pd.factorize(d.cluster.loc[i])[0]
            a=residualize(z.to_numpy(),ids)
            assert np.linalg.matrix_rank(a)==a.shape[1]
            val=maps['ice'][i]
            # All outcomes use log2(1+observed/expected) in the regressions. Technical coverage is relative.
            y=np.log2(1+val)
            controls=y[:,[0]]-y[:,[2,3,4]]
            y=np.concatenate([y,controls],axis=1)
            y=residualize(y.reshape(len(i),-1),ids)
            beta=np.linalg.lstsq(a,y,rcond=None)[0].reshape(a.shape[1],-1,2,6)
            # Test the same slope independently by projection given the other regressors.
            left=a[:,0].copy()
            if len(cols):left-=a[:,1:]@np.linalg.lstsq(a[:,1:],left,rcond=None)[0]
            np.testing.assert_allclose((left@y)/(left@left),beta[0].ravel(),rtol=1e-8,atol=1e-9)
            coefs=aggregate(beta)
            block=[]
            v=aggregate(y.reshape(len(i),-1,2,6)).reshape(len(i),-1)
            for ch in np.unique(c):
                keep=c!=ch
                b=np.linalg.lstsq(a[keep],v[keep],rcond=None)[0]
                block.append(b.reshape(a.shape[1],-1,2))
            block=np.array(block)
            for pi,feature in enumerate(z.columns):
                if feature not in ['me3_d','ac_d','ub_d','atac_d','pc_d','k36me2_d','e_me3_d','ring_d','sum_d']:continue
                for yi,name in enumerate(F+['relative_same','relative_bait','relative_partner']):
                    rows.append(dict(panel=panel,model=model,predictor=feature,n=len(i),n_prom=len(np.unique(ids)),n_sites=d.id.loc[i].nunique(),
                         nchrom=len(np.unique(c)),readout=name,**age_effects(beta[pi,yi]),**jack(block[:,pi,yi],coefs[pi,yi])))
    return pd.DataFrame(rows)

def main(scope):
    d,m=load(scope)
    for key,u in [('sites',d)]:
        write(u,TAB/f'pif_{key}_{scope}.tsv.gz')
    pair,check,reps,trace=pair_tests(d,m)
    for key,u in [('pairs',pair),('checks',check),('library',reps),('selected',trace)]:
        write(u,TAB/f'pif_{key}_{scope}.tsv.gz')
    print(pair.query("method=='ice' and score=='me3_d'")[['panel','n','readout','early_effect','adult_effect','adult_low','adult_high','jack_adult_low','jack_adult_high','difference']].round(4).to_string(index=False))
    reg=joint(d,m)
    write(reg,TAB/f'pif_regressions_{scope}.tsv.gz')
    print(reg.query("predictor=='me3_d' and readout=='oe'")[['panel','model','n','n_prom','early_effect','adult_effect','adult_low','adult_high','jack_adult_low','jack_adult_high','difference']].round(4).to_string(index=False))
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('scope',choices=list(SCOPE)+['all'])
    main(parser.parse_args().scope)
