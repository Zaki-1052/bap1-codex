# investigations/acquisition/trajectory.py
"""Measure the age and genotype effects in the pools not used to define a normal trajectory."""
from tiles import *
from scipy.stats import t as student
from collections import defaultdict
LABELS=['P12_ctrl','P12_mut','adult_ctrl','adult_mut','P12','adult','normal','mut_age','interaction']
MAIN=['gain20','loss20','stable','early30','adult30']
UNIT=['tiles','dyads','stretches']
FOLD_KEYS=['early','late']
JK_T=student.ppf(.975,18)
SCORE_KEYS=[f'{k}_{l}' for k in METRICS for l in LABELS]
PAIR_KEYS=['P12_F','P12_M','adult_F','adult_M','int_F','int_M']
STEPS=[-np.inf,-40,-30,-20,-15,-10,-5,0,5,10,15,20,30,40,np.inf]


def columns():
    fields=['chrom','start','n','nref','visible','masked_cg','n5','clean','wide',
            *[f's{cut}_{e}{a}' for cut in [30,50] for e,a in FOLDS],
            *[f'{k}_{p}' for k in MARKS for p in ['tested','gain','loss']],*KEYS,*[f'pooled{j}' for j in range(16)]]
    return fields


def age_indices(e,a):
    # Each discovery pair includes one female and one male of a single batch/suffix.
    design=np.array([e-1,e+1,a+7,a+9])
    young=np.array([2-e,4-e])
    adult=np.array([10-a,12-a])
    held=np.stack([young,young+4,adult,adult+4])
    assert not np.intersect1d(design,held).size and np.unique(held).size==8
    assert BIO.iloc[design].condition.eq('control').all()
    for j,ids in enumerate(held):
        assert BIO.iloc[ids].sex.tolist()==['female','male']
        assert BIO.iloc[ids].stage.eq('P12' if j<2 else 'adult').all()
        assert BIO.iloc[ids].condition.eq(['control','mutant'][j%2]).all()
    return design,held


def values(x,e,a):
    design,held=age_indices(e,a)
    t=x[[f'total{j}' for j in design]].to_numpy(dtype='f8')
    d={'screen_early':t[:,:2].mean(1),'screen_adult':t[:,2:].mean(1)}
    d['screen']=d['screen_adult']-d['screen_early']
    for k in [*METRICS,'pooled']:
        field=[f'{k}{j}' for j in held.ravel()]
        z=x[field].to_numpy(dtype='f8').reshape(-1,4,2)
        s,f,u,v=z.mean(axis=2).T
        entries=(s,f,u,v,f-s,v-u,u-s,v-f,(v-f)-(u-s))
        if k=='pooled':
            for j in [4,5,8]:d['weighted_'+LABELS[j]]=entries[j]
            continue
        d.update({f'{k}_{l}':v0 for l,v0 in zip(LABELS,entries)})
        if k=='total':
            left=z[:,1]-z[:,0]
            right=z[:,3]-z[:,2]
            for key,y in zip(PAIR_KEYS,np.column_stack([left,right,right-left]).T):d[key]=y
            np.testing.assert_allclose(entries[8],(right-left).mean(1),atol=1e-7)
    for field in ['adult','interaction','normal']:
        s0=d[f'total_{field}']
        d[f'{field}_down5']=(s0 < -5-1e-6).astype('f8')
        d[f'{field}_up5']=(s0 > 5+1e-6).astype('f8')
    d['adult_trunc_loss']=np.maximum(0,-d['total_adult'])
    d['adult_trunc_gain']=np.maximum(0,d['total_adult'])
    d['int_trunc_loss']=np.maximum(0,-d['total_interaction'])
    d['int_trunc_gain']=np.maximum(0,d['total_interaction'])
    d['separated5']=(np.minimum(d['adult_F'],d['adult_M'])>5).astype('f8')
    d['negative5']=(np.maximum(d['adult_F'],d['adult_M'])< -5).astype('f8')
    return pd.DataFrame(d)


def regions(x,s,e,a):
    # All provided windows have cleared the minimum 1-CpG and artifact criteria.
    y=s.screen.to_numpy()
    alltiles=np.ones(len(x),bool)
    primary=x.n.to_numpy()>=5
    check={'gain20':(y>=20),'loss20':(y<=-20),'stable':np.abs(y)<=5}
    for cut in [30,50]:
        z=x[f's{cut}_{e}{a}'].to_numpy()
        check.update({k+str(cut):(z==j) for j,k in enumerate(STATES)})
    yield 'all','all',alltiles
    for k,t in check.items():
        if k in MAIN:yield 'all',k,t
    yield 'primary','all',primary
    for k,t in check.items():yield 'primary',k,primary&t
    for lower in [10,30]:
        yield 'primary',f'gain{lower}',primary&(y>=lower)
        yield 'primary',f'loss{lower}',primary&(y<=-lower)
    for lo,hi in zip(STEPS,STEPS[1:]):
        yield 'range',str(lo)+'_'+str(hi),primary&(y>=lo)&(y<hi)
    extra={'five_depth':(x.n5>=5)&(x.n==x.n5),'ten_CG':x.n>=10,
           'visible':(x.visible==N)&(x.masked_cg==0),'mostly_hidden':x.visible<N/2,
           'wide':x.wide,'no_ring':~x.ring_tested,'no_ring_ub':~x.ring_tested&~x.ub_tested,
           'no_gain':~x.ring_gain&~x.ub_gain,'ring_gain':x.ring_gain,'ub_gain':x.ub_gain,
           'ring_and_ub_gain':x.ring_gain&x.ub_gain,
           'ring_others':x.ring_tested&~x.ring_gain&~x.ring_loss,
           'atac_gain':x.atac_gain,'atac_loss':x.atac_loss}
    for tag,t in extra.items():
        ok=t.to_numpy()&primary
        for name in MAIN:yield tag,name,ok&check[name]
        yield tag,'all',ok
    for name in ['gain20','loss20']:
        for tag in ['early30','adult30','both30','neither30','mixed30']:
            yield 'stratum_'+tag,name,primary&check[name]&check[tag]


def run_weights(start):
    k=np.flatnonzero(np.r_[True,np.diff(start)>N])
    num=np.diff(np.r_[k,len(start)])
    assert num.min()>=1
    w=np.repeat(1/num,num)
    assert np.isclose(w.sum(),len(k))
    return w,len(k)


def by_chrom(x,s,e,a,groups):
    assert x.chrom.nunique()==1 and np.all(np.diff(x.start)>0)
    c=x.chrom.iloc[0]
    d=s.to_numpy()
    out=[]
    n=x.n.to_numpy()
    start=x.start.to_numpy()
    for tag,name,loc in groups:
        mask=np.flatnonzero(loc)
        if not len(mask):continue
        obs=d[mask]
        w,runs=run_weights(start[mask])
        header=dict(chrom=c,early=e,late=a,panel=tag,group=name,tiles=len(mask),
                    dyads=int(n[mask].sum()),stretches=runs)
        out.append(dict(**header,unit='tiles',**dict(zip(s,obs.sum(axis=0)))))
        if (tag in ['all','primary'] and name in ['all',*MAIN]) or tag in ['ring_gain','ub_gain','active_marks']:
            for unit,wt in [('dyads',n[mask]),('stretches',w)]:
                out.append(dict(**header,unit=unit,**dict(zip(s,wt@obs))))
    return out


def jack_sum(table):
    total=table.sum(axis=0)
    return np.vstack([total,total-table])


def margins(values):
    omit=values[1:]
    h=JK_T*np.sqrt(18/19*np.sum((omit-omit.mean(0))**2,axis=0))
    return values[0]-h,values[0]+h


def record(keys,rows,measures,estimates):
    estimates=np.stack(estimates)
    assert estimates.shape==(4,20,len(measures))
    value=estimates.mean(axis=0)
    lo,hi=margins(value)
    mn=estimates[:,0].min(axis=0)
    mx=estimates[:,0].max(axis=0)
    return [dict(**keys,measure=m,value=value[0,i],lo=lo[i],hi=hi[i],min_split=mn[i],max_split=mx[i]) for i,m in enumerate(measures)]


def summarize(df,measures,label,pairs):
    keys=['panel','group','unit']
    allrows=[];omissions={};sizes={}
    assert not df.duplicated([*keys,'early','late','chrom']).any()
    for k,z in df.groupby(keys,sort=False):
        panel,name,unit=k
        prefix=dict(zip(keys,k))
        samples=[];cnts=[]
        for (e,a),p in z.groupby(['early','late'],sort=True):
            d=p.set_index('chrom').reindex(AUTO,fill_value=0)
            counts=jack_sum(d[UNIT].to_numpy())
            sums=jack_sum(d[measures].to_numpy())
            denom=counts[:,UNIT.index(unit),None]
            stat=np.divide(sums,denom,out=np.full_like(sums,np.nan),where=denom>0)
            if unit=='tiles':
                for field in ['adult_down5','adult_up5','interaction_down5','interaction_up5']:
                    j=measures.index(field)
                    assert np.isclose(sums[0,j],np.rint(sums[0,j]))
            row=dict(**prefix,early=e,late=a,n_chrom=len(p))
            row.update(dict(zip(UNIT,counts[0])))
            row.update(dict(zip(measures,stat[0])))
            row.update({'n_'+m:int(round(sums[0,measures.index(m)])) for m in
                        ['adult_down5','adult_up5','interaction_down5','interaction_up5']} if unit=='tiles' else {})
            allrows.append(row)
            samples.append(stat)
            cnts.append(counts[0])
        if len(samples)==4:
            omissions[k]=np.stack(samples)
            sizes[k]=np.stack(cnts)
    write(pd.DataFrame(allrows),TAB/f'{label}_splits.tsv.gz',float_format='%.10g')
    out=[]
    for k,est in omissions.items():
        size=sizes[k]
        prefix=dict(zip(keys,k))
        for col,v in zip(UNIT,size.T):
            prefix[col+'_min']=v.min()
            prefix[col+'_max']=v.max()
        prefix['other']=''
        out.extend(record(prefix,df,measures,est))
        for u,v in pairs:
            k2=(k[0],v,k[2])
            if k[1]==u and k2 in omissions:
                out.extend(record({**prefix,'other':v},df,measures,est-omissions[k2]))
    results=pd.DataFrame(out)
    write(results,TAB/f'{label}.tsv.gz',float_format='%.10g')
    return results


def main():
    details=[]
    for c in AUTO:
        t=monotonic()
        x=load(c,columns(),True)
        x=x[x.clean].reset_index(drop=True)
        for e,a in FOLDS:
            data=values(x,e,a)
            assert np.isfinite(data.to_numpy()).all()
            details.extend(by_chrom(x,data,e,a,regions(x,data,e,a)))
        print(c,len(details),'seconds',round(monotonic()-t,2),flush=True)
    by_ch=pd.DataFrame(details)
    write(by_ch,TAB/'trajectory_chrom.tsv.gz',float_format='%.12g')
    pairs=[('gain20','loss20'),('gain20','stable'),('loss20','stable'),('early30','adult30'),('early30','both30')]
    z=summarize(by_ch,list(data.columns),'trajectory',pairs)
    view=z.query("panel in ['primary','no_gain','no_ring_ub','ring_gain','atac_gain','atac_loss','ub_gain'] and "
                 "group in ['all','gain20','loss20','stable','early30','adult30'] and unit=='tiles' and other=='' and "
                 "measure in ['screen','total_normal','total_mut_age','total_P12','total_adult','total_interaction','mc_adult','hmc_adult','adult_down5','adult_up5']")
    print(view.pivot(index=['panel','group','tiles_min','tiles_max'],columns='measure',values='value').round(3).to_string())


if __name__=='__main__':main()
