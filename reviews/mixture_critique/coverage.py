# reviews/mixture_critique/coverage.py
"""What can the measured DNA reference say outside the jointly measured sites?"""
import numpy as np
import pandas as pd

from measurements import (SEVEN,TWELVE,SCREENS,PRIOR,OUT,ids,nuclei,read,save,site_data,
                          per_window,rates)


def target_index(q,index,y):
    retain=q['arm'].isin(['A','B'])&q[['gain'+s for s in SCREENS]].any(axis=1)
    group=np.full(len(q),-1,dtype='i8')
    group[retain]=np.arange(retain.sum())
    mask=retain.values[index]
    rows=group[index[mask]]
    ix=np.full(len(index),-1,dtype='i8')
    ix[mask]=np.arange(len(rows))
    return q[retain].reset_index(drop=True),ix,rows,y[mask]


def laboratory_grid(libs,y):
    return {s:np.column_stack([y[:,ids(libs,'adult',3-int(s[1]),gt)].mean(1) for gt in ['control','mutant']])
            for s in SCREENS}


def by_nucleus(q,row,positions,counts,lab,window):
    first=np.r_[0,np.flatnonzero(np.diff(positions))+1]
    i=positions[first]
    ct=np.add.reduceat(counts,first)
    assert np.all(np.diff(i)>0)
    values=rates(ct)
    win=window[i]
    labels,reverse,n=np.unique(win,return_inverse=True,return_counts=True)
    chrom=q.chrom.values[labels]
    for screen in SCREENS:
        panel=np.column_stack([values,lab[screen][i]])
        pooled=np.array([np.bincount(reverse,weights=t)/n for t in panel.T]).T
        for arm in ['A','B']:
            flags=(q.arm.values[labels]==arm)&q['gain'+screen].values[labels]
            for parity in ['all','odd','even']:
                use=flags if parity=='all' else flags&(chrom%2==int(parity=='odd'))
                assert use.sum()>0
                cell,ctrl,mut=pooled[use].mean(0)
                yield dict(cell=row.cell,category=row.category,screen=screen,arm=arm,half=parity,
                          windows=use.sum(),dyads=n[use].sum(),ref=cell,control=ctrl,mutant=mut)


def collect(q,index,y,lib):
    sub,slots,window,pools=target_index(q,index,y)
    lab=laboratory_grid(lib,pools)
    cells=read(PRIOR/'atlas_counts.tsv')
    samples=sorted(cells['sample'].unique())
    regions=sorted(cells.region.unique())
    groups=sorted(cells[cells.category=='Granule'].cluster.str.split('_').str[2].unique())
    assert len(groups)==3
    total=np.zeros((len(window),len(TWELVE),2),dtype='i8')
    by_source=np.zeros((len(samples),*total.shape),dtype='i4')
    granule=np.zeros((len(window),len(groups),2),dtype='i8')
    single=[]
    for row,i,a in nuclei(index):
        keep=slots[i]>=0
        i=slots[i[keep]]
        a=a[keep]
        assert (np.diff(i)>=0).all()
        k=TWELVE.index(row.category)
        np.add.at(total[:,k],i,a)
        np.add.at(by_source[samples.index(row.sample),:,k],i,a)
        if k==0:
            label=row.cluster.split('_')[2]
            np.add.at(granule[:,groups.index(label)],i,a)
        single.extend(by_nucleus(sub,row,i,a,lab,window))
    np.testing.assert_array_equal(total,by_source.sum(0))
    np.testing.assert_array_equal(total[:,0],granule.sum(1))
    save(single,'nucleus_measurements.tsv.gz')
    series=[]
    for region in regions:
        take=cells[cells.region==region]['sample'].unique()
        series.append(by_source[[samples.index(x) for x in take]].sum(0))
    reg=np.stack(series,axis=1)
    np.testing.assert_array_equal(reg.sum(1),total)
    def alternatives():
        yield 'all','none',total,TWELVE
        yield 'split','region',np.concatenate([reg[:,:,0],total[:,1:]],axis=1),['G_'+j for j in regions]+TWELVE[1:]
        yield 'split','cluster',np.concatenate([granule,total[:,1:]],axis=1),['G_'+j for j in groups]+TWELVE[1:]
        for label,removed in zip(samples,by_source):
            yield 'omit_sample',label,total-removed,TWELVE
        for k,label in enumerate(regions):
            yield 'omit_region',label,total-reg[:,k],TWELVE
    return sub,window,lab,alternatives()


def bounds(sub,window,lab,alternatives):
    results=[]; coverage=[]
    for case,label,counts,classes in alternatives:
        assert np.all(counts[:,:,1].sum(0)>0)
        for k in [7,12]:
            names=classes[:len(classes)-(12-k)]
            reference=rates(counts[:,:len(names)])
            missing=~np.isfinite(reference)
            # Lower and upper per-CpG levels. Each missing entry gets its own pair of endpoint values.
            z=np.column_stack([np.where(missing,0,reference),np.where(missing,100,reference),
                               *[lab[s] for s in SCREENS]])
            for rule in (['complete','allow_one','all'] if case=='all' else ['complete']):
                good=missing.sum(axis=1)<={'complete':0,'allow_one':1,'all':len(names)}[rule]
                n,v=per_window(window,z,good)
                details=[]
                for i,s in enumerate(SCREENS):
                    avg=[]
                    tag=dict(case=case,label=label,classes=k,rule=rule,screen=s)
                    for arm in ['A','B']:
                        selected=sub['gain'+s]&(sub.arm==arm)&(n>0)
                        if selected.sum()==0:
                            raise ValueError((tag,arm,'No support'))
                        values=v[selected].mean(0)
                        size=len(names)
                        lo=values[:size];hi=values[size:2*size]
                        ctrl,mut=values[2*size+2*i:2*size+2*i+2]
                        avg.append((lo,hi,mut-ctrl,selected.sum(),n[selected].sum()))
                        for name,a,b in zip(names,lo,hi):
                            coverage.append(dict(**tag,arm=arm,cell=name,lower=a,upper=b,
                                                weight_missing=(b-a)/100,ctrl=ctrl,mut=mut))
                    (al,ah,ad,aw,an),(bl,bh,bd,bw,bn)=avg
                    # Distinct classes can be entirely exchanged. The same class cannot
                    # take opposite values at one dyad in two different sample conditions.
                    shifts=(ah-bl)[:,None]-(al-bh)[None,:]
                    np.fill_diagonal(shifts,0.)
                    row,col=np.unravel_index(shifts.argmax(),shifts.shape)
                    results.append(dict(**tag,n_A=aw,n_B=bw,cg_A=an,cg_B=bn,observed=bd-ad,
                               range=shifts.max(),gap=bd-ad-shifts.max(),control_type=names[row],mutant_type=names[col]))
    save(coverage,'coverage_profiles.tsv.gz')
    df=save(results,'coverage_limits.tsv')
    base=read(OUT/'allowed_variation.tsv').set_index('spec')
    for k in [7,12]:
        shared=df.query("classes==@k and case=='all' and rule=='complete'")
        np.testing.assert_allclose(shared.gap.mean(),base.at['shared'+str(k),'avg_gap'],atol=1e-8)
    print(df.groupby(['case','classes','rule']).agg({'gap':['min','mean','max'],'n_A':'min','n_B':'min'}).round(3))
    print(df[df.case=='split'].groupby(['label','classes']).agg({'gap':['min','mean','max'],'n_A':'min','n_B':'min'}))


def heterogeneity():
    u=read(OUT/'nucleus_measurements.tsv.gz')
    keys=['cell','category','half']
    mix=u.groupby([*keys,'arm'])[['ref','control','mutant']].mean().unstack()
    values=mix.xs('A',axis=1,level='arm')-mix.xs('B',axis=1,level='arm')
    values['relative_ctrl']=values.ref-values.control
    values['relative_mut']=values.ref-values.mutant
    values['windows_min']=u.groupby(keys).windows.min()
    values['dyads_min']=u.groupby(keys).dyads.min()
    values=values.reset_index()
    save(values,'nucleus_scores.tsv')
    diagnostics=[]
    for group in ['all','odd','even']:
        df=values[values.half==group]
        for category,v in df.groupby('category'):
            diagnostics.append(dict(category=category,half=group,n=len(v),min_windows=v.windows_min.min(),
                  median_windows=v.windows_min.median(),mean_ctrl_residual=v.relative_ctrl.mean(),
                  sd_ctrl_residual=v.relative_ctrl.std(),min_ctrl_residual=v.relative_ctrl.min(),
                  max_ctrl_residual=v.relative_ctrl.max(),mean_mut_residual=v.relative_mut.mean(),
                  n_as_negative_as_mutant=(v.relative_mut<=0).sum()))
    a=save(diagnostics,'nucleus_summary.tsv')
    print(a[a.half=='all'].round(2).to_string(index=False))
    cross=[]
    for train,evaluate in [('odd','even'),('even','odd')]:
        scores=values.pivot(index=['category','cell'],columns='half',values='relative_ctrl').reset_index()
        sizes=values.pivot(index=['category','cell'],columns='half',values='windows_min').reset_index()
        for category in ['Granule','all']:
            keep=(sizes['odd']>=50)&(sizes['even']>=50)
            if category!='all':keep&=sizes.category==category
            tab=scores[keep].copy()
            tab['x']=tab[train]-tab.groupby('category')[train].transform('mean')
            tab['y']=tab[evaluate]-tab.groupby('category')[evaluate].transform('mean')
            low=tab.nsmallest(int(np.ceil(len(tab)/10)),'x')
            high=tab.nlargest(len(low),'x')
            cross.append(dict(category=category,train=train,evaluation=evaluate,n=len(tab),group_n=len(low),
                              correlation=tab.x.corr(tab.y),train_low=low.x.mean(),train_high=high.x.mean(),
                              evaluation_low=low.y.mean(),evaluation_high=high.y.mean()))
    print(save(cross,'nucleus_crosscheck.tsv').round(3).to_string(index=False))


if __name__=='__main__':
    q,libs,index,y,*rest=site_data()
    bounds(*collect(q,index,y,libs))
    heterogeneity()
