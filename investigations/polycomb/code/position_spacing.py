# investigations/polycomb/code/position_spacing.py
"""Separate transformation spacing, between-library normalization and baseline adjustment."""
import numpy as np
import pandas as pd
from scipy.stats import rankdata

from helpers import TAB,read,write
from k36_six import pairs
from me1_within import inputs,interaction,design,uncertainty
from position_scales import positive_subset,outcomes
from side_evidence import chromosome_draws
from within_orientation import balanced,features

ORDER=['usual','pooled_rank','standard_log','rank','rank_baseline']
TERMS={
    'total':[-1.,0.,0.,0.,1.],
    'spacing':[-.5,.5,-.5,.5,0.],
    'standardization':[-.5,-.5,.5,.5,0.],
    'control_scale':[0.,0.,0.,-1.,1.],
    'rank_minus_log_at_shared_distribution':[0.,0.,-1.,1.,0.],
    'pooled_rank_minus_log':[-1.,1.,0.,0.,0.],
    'standard_log_minus_log':[-1.,0.,1.,0.,0.],
    'rank_minus_pooled_rank':[0.,-1.,0.,1.,0.]}


def convert(values):
    # Build a common ECDF only from the four assignment measurements.
    # For the nonuniform scale, invert using the same midpoint convention.
    assert values.shape[1]==4
    uniform=(rankdata(values,axis=0)-.5)/len(values)
    rank=(rankdata(values,axis=None).reshape(values.shape)-.5)/values.size
    point=np.sort(values.ravel())
    u=(np.arange(len(point))+.5)/len(point)
    np.testing.assert_allclose(np.interp(rank,u,point),values,atol=1.e-12)
    qnorm=np.interp(uniform,u,point)
    for j in range(4):
        order=np.argsort(values[:,j])
        assert (np.diff(qnorm[order,j])>=0.).all() and (np.diff(rank[order,j])>=0.).all()
    return {'usual':values,'pooled_rank':rank,'standard_log':qnorm,'rank':uniform}


def selections(x,v,prior):
    keep=pd.Index(prior.id.unique())
    assert len(keep)==1449
    runs=[];ties=[];samples=[]
    ref=(rankdata(v,axis=0)-.5)/len(v)
    for i,(pick,base,test) in enumerate(pairs('balanced')):
        use=np.r_[pick,pick+6]
        assert len(set(np.r_[pick,base,test]))==6
        known=prior[prior.split==i].set_index(['method','id'])
        for name,values in convert(v[:,use]).items():
            score=values[:,2:].mean(axis=1)-values[:,:2].mean(axis=1)
            if name=='rank':
                np.testing.assert_allclose(ref[:,use],values)
            nom=pd.Series(score.round(10)).groupby(x.id,sort=False)
            high=nom.idxmax().loc[keep]
            low=nom.idxmin().loc[keep]
            same=high.eq(low)
            for gene in keep[same.to_numpy()]:
                ties.append(dict(method=name,split=i,id=gene))
            t=pd.DataFrame(dict(id=keep,high=high.to_numpy(),low=low.to_numpy()))
            if name in ['usual','rank']:
                q=known.loc[name].loc[keep]
                np.testing.assert_array_equal(x.block.to_numpy()[t.high],q.high)
                np.testing.assert_array_equal(x.block.to_numpy()[t.low],q.low)
            samples.append(dict(method=name,split=i,n=len(values),maximum=values.max(),minimum=values.min(),
                     amp_ctrl=values[:,:2].std(axis=0).mean(),amp_mut=values[:,2:].std(axis=0).mean(),
                     min_change=np.min(score),max_change=np.max(score),ties=int(same.sum())))
            runs.append((i,name,t,base,test))
    tab=pd.DataFrame(ties,columns=['method','split','id'])
    write(tab,TAB/'position_spacing_ties.tsv')
    write(pd.DataFrame(samples),TAB/'position_spacing_inputs.tsv')
    valid=keep.difference(tab.id)
    assert len(valid)>.95*len(keep)
    print('Common genes',len(valid),'omitted for additional ties',len(keep)-len(valid),flush=True)
    return runs,valid,ref


def assignments(x,v,prior,specification):
    runs,valid,rank=specification
    support=[];traces=[];groups={k:[] for k in ORDER}
    held=v[:,6:]-v[:,:6]
    percentiles=rank[:,6:]-rank[:,:6]
    for i,name,t,base,test in runs:
        current=t[t.id.isin(valid)].copy()
        h=current.high.to_numpy()
        l=current.low.to_numpy()
        assert (h!=l).all()
        order=current.id.to_numpy()
        np.testing.assert_array_equal(x.id.iloc[h],order)
        np.testing.assert_array_equal(x.id.iloc[l],order)
        z=held[:,test].mean(axis=1)
        q=percentiles[:,test].mean(axis=1)
        for label in [name]+(['rank_baseline'] if name=='rank' else []):
            c=rank if label=='rank_baseline' else v
            f=features(x,c[:,base].mean(axis=1),'sequence','none',[],'initial')
            w,stat=balanced(x,h,l,f)
            mass=w[h,0]
            if len(valid)==1449 and label in ['usual','rank_baseline']:
                old=prior[(prior.method==name)&(prior.split==i)].set_index('id').loc[order]
                np.testing.assert_allclose(mass,old.weight,atol=1.e-8)
            support.append(dict(rule=label,split=i,verified_signal=mass@(z[h]-z[l]),
                        verified_percentile=mass@(q[h]-q[l]),**stat))
            traces.append(pd.DataFrame(dict(id=order,high=x.block.to_numpy()[h],low=x.block.to_numpy()[l],
                     weight=mass,split=i,rule=label)))
            groups[label].append(np.stack([h,l,mass/36.]))
    write(pd.DataFrame(support),TAB/'position_spacing_support.tsv')
    write(pd.concat(traces,ignore_index=True),TAB/'position_spacing_pairs.tsv.gz')
    for label,records in groups.items():
        a=np.stack(records)
        assert a.shape==(36,3,len(valid))
        h=a[:,0].astype(int);l=a[:,1].astype(int)
        assert np.all(x.id.to_numpy()[h]==x.id.to_numpy()[h[0]])
        yield label,h,l,a[:,2]


def estimate(info,meta):
    rows=[];samples=[]
    for kind in ['share','ordering']:
        for label,coef in [(x,v) for x,v in zip(ORDER,np.eye(5),strict=True)]+list(TERMS.items()):
            fits=[]
            for age in ['early','adult']:
                y=np.asarray([info[k][age,kind][2] for k in ORDER])
                boot=np.asarray([info[k][age,kind][1] for k in ORDER])
                values=np.asarray(coef)@y
                # outcomes() stores resampled genotype differences, with
                # identical chromosome draws in each of the five analyses.
                assert boot.shape==(5,3000)
                b=np.asarray(coef)@boot
                model=design(meta[age])(values)
                width=uncertainty(model)
                lo,hi=np.quantile(b,[.025,.975])
                f=(dict(**model,low=model['estimate']-width,high=model['estimate']+width,
                        chr_low=lo,chr_high=hi),b,values,np.split(values,2))
                fits.append(f)
                rows.append(dict(part=label,metric=kind,age=age,**f[0]))
                s=meta[age]
                samples.append(pd.DataFrame(dict(sample=s.key,condition=s.condition,level=values,
                         collection=s.collection,sex=s.sex)).assign(part=label,metric=kind,age=age))
            combined=interaction(*fits)
            rows.append(dict(part=label,metric=kind,age='adult_minus_early',**combined))
    t=pd.DataFrame(rows)
    for _,g in t.groupby(['metric','age']):
        f=g.set_index('part').estimate
        np.testing.assert_allclose(f['rank_baseline']-f['usual'],f['total'],atol=1.e-10)
        np.testing.assert_allclose(f['total'],f[['spacing','standardization','control_scale']].sum(),atol=1.e-10)
    return t,pd.concat(samples,ignore_index=True)


def run():
    d,raw,meta,logs,_=inputs('map30','initial')
    prior=read(TAB/'position_scales_pairs.tsv.gz')
    keep=positive_subset(d,raw).to_numpy()
    x=d[keep].reset_index(drop=True)
    x['first']=False;x['last']=False
    v=logs['k36'][keep]
    plan=selections(x,v,prior)
    results={}
    for label,h,l,mass in assignments(x,v,prior,plan):
        fn=chromosome_draws(x.chrom.to_numpy()[h[0]])
        values,_=outcomes(h,l,mass,keep,meta,raw,x.bp.to_numpy(),fn)
        results[label]=values
    t,obs=estimate(results,meta)
    if len(plan[1])==1449:
        check=read(TAB/'position_scales_estimates.tsv')
        for label in ['usual','rank_baseline']:
            old=check[(check.method==label.split('_')[0])&(check.comparison=='absolute')]
            new=t[t.part==label].rename(columns={'metric':'statistic'})
            fields=['estimate','low','high','chr_low','chr_high']
            np.testing.assert_allclose(old.sort_values(['age','statistic'])[fields],
                       new.sort_values(['age','statistic'])[fields],atol=1.e-7)
    write(t,TAB/'position_spacing_effects.tsv')
    write(obs,TAB/'position_spacing_samples.tsv.gz')
    print(t[(t.metric=='share')&t.age.isin(['adult','adult_minus_early'])][
      ['part','age','estimate','low','high','chr_low','chr_high']].round(4).to_string(index=False))


if __name__=='__main__':
    run()
