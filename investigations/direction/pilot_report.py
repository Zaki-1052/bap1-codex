# investigations/direction/pilot_report.py
"""Evaluate paired genotype differences, measurement support and sensitivity to missing strands."""
from pilot_all import *
from summarize import ranges

SIGNED=['higher','lower','tied','plus']
GROUP_KEYS=['mode','group']
TYPED=['pilot','reference7','reference79','pilot_7','pilot_79','pilot_T','depth','depth_diff',
       'both','control_T','mutant_T','single_raw','single_adj7','single_adj79','shifted_coverage']
PAIRED=['both_strands','one_each','has_common_pair']
DISPLAY=['gain','loss','stable','all','gain_ac_loss','gain_both','gain_neither','loss_ac_loss','atac_gain','atac_loss']


def restore():
    h=read(TAB/'pilot_direction.tsv.gz',dtype={'screen':str})
    assert np.array_equal(h.row,np.arange(len(h)))
    with np.load(TAB/'pilot_direction.npz') as data:
        a,b=data['matrix'],data['signed']
        assert data['signals'].tolist()==SIGNALS and data['features'].tolist()==FEATURES
        assert data['response'].tolist()==RESPONSE
    assert len(a)==len(b)==len(h) and (a[:,0,0]==h.n).all() and (b[:,0,0]==h.n).all()
    assert not h.duplicated(['chrom','mode','group','sample','screen']).any()
    return h,a,b


def expand(h,mat,sig):
    for k,d in h.groupby(GROUP_KEYS):
        seen=pd.MultiIndex.from_product([ROSTER,['1','2'] if k[1] in AGE_GROUPS else ['0'],AUTO])
        p=d.assign(early=d.screen.str[0]).set_index(['sample','early','chrom']).reindex(seen,fill_value=-1)
        loc=p.row.to_numpy()
        ok=loc>=0
        def group(data):
            z=(data[loc]*ok[:,None,None]).reshape(4,-1,19,*data.shape[1:])
            total=z.sum(2,keepdims=True)
            return np.concatenate([total,total-z],axis=2)
        yield k,group(mat),group(sig)


def regression(m):
    p=len(FEATURES)
    xx,xy=m[...,:p],m[...,p:]
    cond=np.linalg.cond(xx)
    if not np.isfinite(cond).all() or cond.max()>1e4:raise ValueError(cond.max())
    b=np.linalg.solve(xx,xy)
    y=xy[...,0,:]/xx[...,0,0,None]
    times=[]
    for i in [1,3]:
        var=xx[...,i,i]-xx[...,0,i]**2/xx[...,0,0]
        cov=xy[...,i,:]-xx[...,0,i,None]*y
        times.append(cov/var[...,None])
    np.testing.assert_allclose(xx@b,xy,atol=1e-6)
    return np.concatenate([y[...,None,:],np.stack(times,axis=-2),b],axis=-2)


def results(key,signal,design,n,mode,group,screen,tag,entries):
    # signal is mouse x screen x (genome and omissions) x estimands.
    # Compare within the recorded pilot-donor batches. Age selections use
    # the other two adult control pools for both members of each comparison.
    beta=np.stack([signal[v]-signal[u] for u,v in PAIR.values()])
    ctr,mut=signal[[0,1]].mean(0),signal[[3,2]].mean(0)
    np.testing.assert_allclose(beta.mean(0),mut-ctr,atol=1e-8)
    prefix=dict(mode=mode,group=group,comparison=key)
    for j,sample in enumerate(ROSTER):
        for l,suf in enumerate(screen):
            row=dict(**prefix,sample=sample,screen=suf,adult_holdout=ADULT[j],n=int(n[j,l,0]))
            if entries is not None:
                extra=entries[j,l,0]
                assert sum(extra[:3])==row['n']
                row.update(dict(zip(SIGNED,extra.astype(int))))
            for i,(metric,response) in enumerate(design):
                tag[0].append(dict(**row,metric=metric,response=response,value=signal[j,l,0,i]))
    pairs=beta[:,:,0].mean(1)
    counts=n[:,:,0]
    support={f'n_{name}':int(counts[j].min()) for j,name in enumerate(ROSTER)}
    for group_name,selection in [('mutant_minus_control',beta.mean(0)),('control',ctr),('mutant',mut)]:
        bounds=ranges(selection)
        for i,(metric,response) in enumerate(design):
            row=dict(**prefix,result=group_name,metric=metric,response=response,**support,**{k:v[i] for k,v in bounds.items()})
            if group_name=='mutant_minus_control':
                row.update(pair1=pairs[0,i],pair2=pairs[1,i])
            tag[1].append(row)
    for estimate,values in zip(['pair1','pair2'],beta):
        bounds=ranges(values)
        for i,(metric,response) in enumerate(design):
            tag[2].append(dict(**prefix,result=estimate,metric=metric,response=response,**support,
               **{k:v[i] for k,v in bounds.items()}))


def main():
    h,a,b=restore()
    tags=([],[],[]);fail=[]
    for (mode,group),x,r in expand(h,a,b):
        screen=['1','2'] if group in AGE_GROUPS else ['0']
        cols=RESPONSE.copy()
        if mode in PAIRED:
            cols=[j for j in cols if j not in ['reference7','reference79','pilot_7','pilot_79','single_adj7','single_adj79']]
        use=[RESPONSE.index(c) for c in cols]
        for j,label in enumerate(SIGNALS):
            n=r[:,:,:,j,0]
            rate=np.min(n,axis=(1,2)).astype(int)
            if rate.min()<30:
                fail.append(dict(mode=mode,group=group,class_name=label,
                          **{name:int(v) for name,v in zip(ROSTER,rate)},why='fewer than 30 on an omission'))
                if n.min()<1:continue
            if label=='all':
                if n.min()<30:continue
                reg=regression(x)[...,use]
                obs=reg.reshape(*reg.shape[:3],-1)
                design=[(v,k) for v in PARAMS for k in cols]
                np.testing.assert_allclose(reg[:,:,:,0,:],r[:,:,:,j,5:][...,use]/n[...,None],atol=1.e-8)
                entries=None
            else:
                obs=r[:,:,:,j,5:][...,use]/n[...,None]
                design=[('gap',k) for k in cols]
                entries=r[:,:,:,j,1:5]
            if 'pilot_7' in cols:
                np.testing.assert_allclose(obs[...,cols.index('pilot_7')],
                   obs[...,cols.index('pilot')]-obs[...,cols.index('reference7')],atol=1.e-7)
            results(label,obs,design,n,mode,group,screen,tags,entries)
    write(pd.DataFrame(fail),TAB/'pilot_limits.tsv')
    tables=[]
    for label,x in zip(['mice','effects','genotypes'],tags):
        d=pd.DataFrame(x)
        write(d,TAB/f'pilot_{label}.tsv.gz',float_format='%.10g')
        tables.append(d)
    samples,tab,pairs=tables
    # Compare direct signed results with the earlier independent code
    # using panel-only dyads and the opposite-batch screen.
    check=read(TAB/'strand_pilot.tsv.gz')
    prior=check.query("metric=='gap' and procedure=='raw' and arm in ['gain','loss']")
    q=samples.query("mode=='both_strands' and group in ['gain','loss'] and metric=='gap' and response=='pilot'")
    x=q.groupby(['sample','comparison','group']).value.mean()
    errors=[]
    prior=prior[prior.class_name.isin(SIGNALS)]
    assert set(prior.class_name)==set(SIGNALS[1:])
    for r in prior.itertuples():
        current=x.loc[r.animal,r.class_name,r.arm]
        errors.append(abs(current-r.value))
    print('first pilot check agreement',len(errors),max(errors),flush=True)
    assert len(errors)==40 and max(errors)<1.e-7
    view=tab[(tab.result=='mutant_minus_control')&tab.group.isin(DISPLAY)&tab['mode'].isin(
         ['both_strands','single_adjusted','paired_normal'])&tab.metric.isin(['A','TM','B','shift_A'])&tab.response.eq('pilot')]
    print(view.pivot(index=['group','mode','n_mut_3201'],columns='metric',values='value').round(3).to_string(),flush=True)
    print('Output dimensions',[q.shape for q in tables],flush=True)


if __name__=='__main__':main()
