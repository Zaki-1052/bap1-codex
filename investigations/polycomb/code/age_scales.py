# investigations/polycomb/code/age_scales.py
"""Assess age-dependent separation under monotone and affine changes in sequencing signal scale."""
from age_interaction import *
from measure import get_signal,binned_average

def controls(d):
    core=center_window(d,4001)
    high=read(TAB/'late_reference.tsv.gz')
    high['landmark']='reference_'+high.index.astype(str)
    high=center_window(high,4001)
    high['persistent']=high.also_P60&~high.active_reference
    keep=~high.held&~overlap_mask(high,core)
    high=high[keep].copy()
    high['group']='positive'
    low=read(TAB/'original_me3_ac.tsv.gz')
    low['landmark']='legacy_'+low.index.astype(str)
    low=center_window(low,4001)
    clean4=clean(low).clean&~overlap_mask(low,bed(GAPS))
    keep=low.clean&~low.chrom.isin(HOLDOUT)&clean4&~overlap_mask(low,core)
    for ref in ['P60_me3','normal_me3']:
        keep&=~overlap_mask(low,bed(PATHS[ref]))
    low=low[keep].copy()
    low['persistent']=overlap_mask(point(low),bed(PATHS['P60_ac']))
    low['group']='active'
    columns=['landmark',*COLUMNS,'center','persistent','group']
    y=pd.concat([high[columns],low[columns]],ignore_index=True)
    assert y.landmark.is_unique and not overlap_mask(y,core).any()
    assert (y.end-y.start==4001).all() and (y.start==y.center-2000).all()
    print(y.groupby(['group','persistent']).size().to_string(),flush=True)
    return y

def plot_reference(y):
    cols=ordered_tracks('P12')+ordered_tracks('adult')
    raw=pd.DataFrame(index=y.index,columns=cols,dtype='f8')
    for chrom,i in y.groupby('chrom').indices.items():
        q=y.iloc[i]
        for key in cols:
            raw.loc[i,key]=binned_average(get_signal(chrom,key),q.start.to_numpy(),q.end.to_numpy())
    saved=read(TAB/'late_reference.tsv.gz')
    saved['landmark']='reference_'+saved.index.astype(str)
    yes=y.group=='positive'
    z=saved.set_index('landmark').loc[y.loc[yes,'landmark']]
    np.testing.assert_allclose(z[cols[8:]],raw.loc[yes,cols[8:]],rtol=1e-6,atol=1e-6)
    assert raw.notna().all().all()
    write(pd.concat([y,raw],axis=1),TAB/'timing_reference_plot.tsv.gz',float_format='%.9g')

def sample_signal(method,d,y):
    if method=='plot':
        z=read(TAB/'timing_reference_plot.tsv.gz')
        assert z.landmark.equals(y.landmark)
        samples=[ordered_tracks(a) for a in ('P12','adult')]
        values=[];ref=[]
        for cols in samples:
            values.append(fetch('ub','local',columns=['row',*cols]).set_index('row').loc[d.row,cols].to_numpy())
            ref.append(z[cols].to_numpy())
        yield 'plot',samples,values,ref
    elif method=='raw':
        for mode in ['map30','unique','mono','short','long','all','overlap']:
            samples=[];values=[];ref=[]
            for age in ['early','adult']:
                m,x=fq.matrix(age,mode=mode)
                m=m.sort_values(['condition','rep'])
                cols=m.key.to_list()
                samples.append(cols)
                scale=1e6/m.depth.to_numpy()
                values.append(x.loc[d.landmark,cols].to_numpy()*scale)
                ref.append(x.loc[y.landmark,cols].to_numpy()*scale)
            yield mode,samples,values,ref
    else:raise ValueError(method)

def weighted_superiority(z,h,l):
    # P(site from H > site from L) + half the ties for independent weighted draws.
    order=np.argsort(z,kind='stable')
    first=np.r_[0,np.flatnonzero(np.diff(z[order]))+1]
    ph=np.add.reduceat(h[order],first)
    pl=np.add.reduceat(l[order],first)
    return ph@(np.cumsum(pl)-.5*pl)

def tests(x):
    rng=np.random.default_rng(13059)
    for k in [x[:65,0],rng.integers(0,20,65),np.ones(65)]:
        h,l=rng.dirichlet(np.ones(65),size=2)
        truth=h@((k[:,None]>k[None,:])+.5*(k[:,None]==k[None,:]))@l
        np.testing.assert_allclose(truth,weighted_superiority(k,h,l),atol=1e-8)
        np.testing.assert_allclose(truth,weighted_superiority(5*k+13,h,l),atol=1e-8)
        np.testing.assert_allclose(1-truth,weighted_superiority(k,l,h),atol=1e-8)

def compare(application):
    d=broader()
    y=controls(d)
    mix=weights(d)
    if application=='controls':return plot_reference(y)
    log=[];results=[];scales=[]
    for mode,samples,values,ref in sample_signal(application,d,y):
        tests(values[0])
        ranges=[]
        for age,obs,labels in zip(['P12','adult'],ref,samples,strict=True):
            selected=y.group.eq('positive').to_numpy(); both=y.persistent.to_numpy()
            med_hi=np.median(obs[selected],axis=0);med_lo=np.median(obs[~selected],axis=0)
            persistent=np.median(obs[selected&both],axis=0)-np.median(obs[~selected&both],axis=0)
            denominator=med_hi-med_lo
            assert np.isfinite(obs).all() and min(denominator.min(),persistent.min())>0
            ranges.append(dict(median=med_hi,span=denominator,persistent=persistent))
            for j,k in enumerate(labels):
                scales.append(dict(mode=mode,age=age,sample=k,high=med_hi[j],low=med_lo[j],difference=denominator[j],
                                   narrower=persistent[j],high_n=selected.sum(),low_n=(~selected).sum()))
        for (pop,rule),a in mix.items():
            h,l=a.T
            contrast={}
            for i,(age,z) in enumerate(zip(['P12','adult'],values,strict=True)):
                u=h@z;v=l@z
                p=np.array([weighted_superiority(z[:,j],h,l) for j in range(z.shape[1])])
                # Mean rank over all 5,037 sites is a separate, scale-free quantity.
                ranks=(st.rankdata(z,axis=0)-.5)/len(z)
                scores={'ratio':np.log2(u/v),'probability':p-.5,'mean_rank':(h-l)@ranks,'difference':u-v}
                for label,denominator in ranges[i].items():
                    scores[label]=(u-v)/denominator
                for k,name in enumerate(samples[i]):
                    log.append(dict(mode=mode,population=pop,rule=rule,age=age,sample=name,rep=k%4+1,
                                condition='ctrl' if k<4 else 'mut',upper=u[k],lower=v[k],
                                **{key:val[k] for key,val in scores.items()}))
                for key,val in scores.items():
                    if age=='P12' and rule in ['balance_A','balance_B']:
                        val=val[[2,3,6,7]] if rule=='balance_A' else val[[0,1,4,5]]
                    contrast.setdefault(key,[]).append(val)
            for key,pair in contrast.items():
                results.append(dict(mode=mode,population=pop,rule=rule,statistic=key,**estimate(pair)))
    q=pd.DataFrame(results)
    primary=read(TAB/f'timing_{application}_effects.tsv.gz')
    primary=primary[(primary.region=='local')&(primary.summary=='ratio')]
    keys=['mode','population','rule']
    expected=primary.set_index(keys).interaction
    actual=q[q.statistic=='ratio'].set_index(keys).interaction
    assert set(actual.index)==set(expected.index)
    np.testing.assert_allclose(expected,actual.loc[expected.index],atol=1e-6)
    write(q,TAB/f'timing_{application}_scales.tsv')
    write(pd.DataFrame(scales),TAB/f'timing_{application}_ranges.tsv')
    write(pd.DataFrame(log),TAB/f'timing_{application}_scaled_libraries.tsv.gz')
    print(q.query("mode in ['plot','map30','unique','mono'] and population=='primary' and rule in ['base','balance_A','balance_B']")[[
         'mode','rule','statistic','early','adult','interaction','low','high','unpaired_low','unpaired_high']].round(4).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('application',choices=['controls','plot','raw'])
    compare(p.parse_args().application)
