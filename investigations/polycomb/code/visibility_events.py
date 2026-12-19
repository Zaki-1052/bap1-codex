# investigations/polycomb/code/visibility_events.py
"""Refit the peak acquisition and raw RING1B comparisons with reference visibility balanced."""
import warnings

import numpy as np
import pandas as pd
from scipy import stats

from branches import BalanceFailure, PerfectSeparationWarning, weigh
from events import compare as frequency
from helpers import AUTO, TAB, read, write
from ring import BASE, raw_data
from ring_rates import attach
from visibility import COVARIATES

MODELS={'raw':[], 'context':BASE,
        'ring_base':BASE+['earlier_ctrl','me3_c'],
        'ring_k36':BASE+['earlier_ctrl','me3_c','k36me2_d','e_me3_d']}
ENDPOINTS={'joint':['relative_new','cross','cross_both','GT1','ring_gain'],
           'acquired':['ring_gain','reproducible','map30_both_strict','map30_plus'],
           'K36_given_P12':['relative_new','cross','GT1'],
           'P12_given_K36':['relative_new','cross','GT1']}


def inputs():
    d,y=raw_data()
    d=attach(d)
    v=read(TAB/'visibility_summit.tsv.gz').set_index('landmark').loc[d.landmark]
    assert np.array_equal(v.chrom,d.chrom) and np.array_equal(v.start+2000,d.center)
    z=pd.concat([d,v[COVARIATES].reset_index(drop=True)],axis=1)
    assert z.columns.is_unique
    z['joint']=z.early.eq(3)&z.k36.eq(1)
    assert z.joint.sum()==694 and z.relative_new.sum()==54
    assert (z.joint&z.relative_new).sum()==41
    primary=y['map30'][:,[0,1,2,4,5,6]]
    for label,j in [('primary_c',slice(0,3)),('primary_m',slice(3,6))]:
        for i,col in enumerate(primary[:,j].T):
            z[f'{label}{i}']=col
    return z


def groups(x):
    for name in ENDPOINTS:
        if name=='joint':
            yield name,x.assign(case=x.joint)
        elif name=='acquired':
            yield name,x.assign(case=x.relative_new)
        elif name=='K36_given_P12':
            yield name,x[x.early.eq(3)].assign(case=x.k36.eq(1))
        elif name=='P12_given_K36':
            yield name,x[x.k36.eq(1)].assign(case=x.early.eq(3))


def support(d):
    tiers=pd.cut(d.fraction,bins=[-1,.05,.1,.2,.3,1],include_lowest=True)
    rows=[]
    for k,t in d.groupby(tiers,observed=True):
        rows.append(dict(low=k.left,high=k.right,n=len(t),joint=t.joint.sum(),
                n_acquired=t.relative_new.sum(),acquired_joint=(t.joint&t.relative_new).sum(),
                n_ring=t.ring_gain.sum(),ring_acquired=(t.relative_new&t.ring_gain).sum(),
                n_cross=t.cross.sum(),n_above_one=t.GT1.sum(),median_delta=t.me3_d.median(),
                typical_run=t.clear_mid.median(),eligible180=t.usable180.mean()))
    strata=pd.DataFrame(rows)
    assert strata.n.sum()==len(d) and strata.n_acquired.sum()==54
    print(strata.round(4).to_string(index=False),flush=True)
    write(strata,TAB/'visibility_tiers.tsv')
    # Actual denominators and both directions under unadjusted restrictions.
    filters={'all':np.ones(len(d),bool),'N_le_5pc':d.fraction<=.05,'N_le_10pc':d.fraction<=.1,
             'N_gt_10pc':d.fraction>.1,'none_in_401':d.mask401.eq(0),'none_in_1001':d.mask1001.eq(0),
             'eligible180':d.usable180.ge(.8),'clear_2kb':d.clear_mid.ge(2000/4001),
             'held':d.held}
    results=[]
    for name,keep in filters.items():
        for exposure,y in groups(d[keep]):
            for endpoint in ENDPOINTS[exposure]:
                vals=frequency(y,y.case,y[endpoint],endpoint,name)
                if min(vals['events_case'],vals['events_other'])==0:
                    vals['rr_lo']=vals['rr_hi']=np.nan
                results.append(dict(exposure=exposure,**vals))
    write(pd.DataFrame(results),TAB/'visibility_restrictions.tsv')


def estimates(group,name,exposure,additional):
    fields=MODELS[name]+(COVARIATES if additional else [])
    target=group.case.to_numpy()
    with warnings.catch_warnings():
        warnings.simplefilter('error',PerfectSeparationWarning)
        a,b,diagnostic=weigh(target,group[fields])
    outcomes=ENDPOINTS[exposure]
    values=group[outcomes].to_numpy(dtype='f8')
    h=a@values
    l=b@values
    qc=dict(n_case=target.sum(),n_rest=(~target).sum(),ess_case=1/(a@a),ess_rest=1/(b@b),
            n_terms=len(fields),max_smd=diagnostic.weighted_smd.abs().max() if fields else 0.,
            fraction_first=a@group.fraction,fraction_second=b@group.fraction,
            usable180_first=a@group.usable180,usable180_second=b@group.usable180)
    events={k:dict(**qc,events_case=group[k][target].sum(),events_rest=group[k][~target].sum(),
                 rate_case=x,rate_rest=y,difference=x-y,relative=x/y if x*y>0 else np.nan)
                 for k,x,y in zip(outcomes,h,l,strict=True)}
    signal=None
    if exposure=='acquired':
        cols=[f'primary_{s}{j}' for s in ['c','m'] for j in range(3)]
        y=group[cols].to_numpy()
        signal=np.log2((a@y)/(b@y))
        assert np.isfinite(signal).all()
    return events,signal,a,b


def bounds(point,omitted,log=False):
    v=np.asarray(omitted)
    if not (np.isfinite(v).all() and np.isfinite(point)):
        return np.nan,np.nan
    if log:
        assert v.min()>0 and point>0
        v=np.log(v)
        point=np.log(point)
    n=len(v)
    error=np.sqrt(np.sum((v-v.mean())**2)*(n-1)/n)
    width=stats.t.ppf(.975,n-1)*error
    result=np.array([point-width,point+width])
    return np.exp(result) if log else result


def compare(d):
    outputs=[]
    omission=[]
    weight_table=[]
    errors=[]
    signals=[]
    for exposure,g in groups(d):
        assert set(g.chrom)==set(AUTO)
        for model in MODELS:
            if model.startswith('ring') and exposure!='acquired':
                continue
            results={}
            tag=dict(exposure=exposure,model=model)
            for omitted in ['none']+AUTO:
                x=g if omitted=='none' else g[g.chrom.ne(omitted)]
                for adjustment in [False,True]:
                    context=dict(**tag,omitted=omitted,visibility=adjustment)
                    try:
                        e,s,a,b=estimates(x,model,exposure,adjustment)
                    except (BalanceFailure,PerfectSeparationWarning) as err:
                        errors.append(dict(**context,reason=str(err)))
                        continue
                    if omitted=='none':
                        weight_table.append(pd.DataFrame(dict(landmark=x.landmark,first=a,second=b)).assign(**context))
                    for key,values in e.items():
                        results[key,adjustment,omitted]=values
                        omission.append(dict(**context,endpoint=key,**values))
                    if s is not None:
                        first,second=np.split(s,2)
                        delta=second-first
                        interval=stats.t.ppf(.975,2)*delta.std(ddof=1)/np.sqrt(3)
                        signals.append(dict(**context,effect=delta.mean(),low=delta.mean()-interval,high=delta.mean()+interval,
                                            ctrl=first.mean(),mut=second.mean(),min=delta.min(),max=delta.max()))
            for endpoint in ENDPOINTS[exposure]:
                expected=[(endpoint,b,k) for b in [False,True] for k in ['none']+AUTO]
                if not all(k in results for k in expected):
                    continue
                def vector(metric,which):
                    return np.array([results[endpoint,which,k][metric] for k in ['none']+AUTO])
                for flag in [False,True]:
                    row=dict(**tag,visibility=flag,endpoint=endpoint,**results[endpoint,flag,'none'])
                    for metric in ['relative','difference']:
                        log=metric=='relative'
                        vals=vector(metric,flag)
                        row[metric+'_low'],row[metric+'_high']=bounds(vals[0],vals[1:],log)
                        if flag:
                            initial=vector(metric,False)
                            delta=vals/initial if log else vals-initial
                            row[metric+'_change']=delta[0]
                            row[metric+'_change_low'],row[metric+'_change_high']=bounds(delta[0],delta[1:],log)
                    outputs.append(row)
        print('finished',exposure,'errors',len(errors),flush=True)
    df=pd.DataFrame(outputs)
    signal=pd.DataFrame(signals)
    print(df[df.endpoint.isin(['ring_gain','relative_new'])][['exposure','model','visibility','endpoint',
                'n_case','n_rest','ess_case','ess_rest','events_case','events_rest','rate_case','rate_rest',
                'relative','relative_low','relative_high','relative_change','relative_change_low','relative_change_high']].round(4).to_string(index=False))
    print(signal[signal.omitted.eq('none')].round(4).to_string(index=False))
    prior=read(TAB/'ring_matched.tsv')
    for model,old in [('raw','raw'),('context','context'),('ring_base','baseline_me3'),('ring_k36','plus_K36')]:
        earlier=prior[prior.model.eq(old)].set_index('feature')
        equivalent=df[df.exposure.eq('acquired')&df.model.eq(model)&~df.visibility]
        for q in equivalent.itertuples():
            row=earlier.loc[q.endpoint]
            np.testing.assert_allclose([q.rate_case,q.rate_rest,q.relative,q.relative_low,q.relative_high],
                                      [row.new,row.rest,row.relative,row.relative_low,row.relative_high],atol=1e-8)
    print('verified equivalent ring models against the earlier numerical results',flush=True)
    write(df,TAB/'visibility_events.tsv')
    write(pd.DataFrame(omission),TAB/'visibility_omissions.tsv.gz')
    write(signal,TAB/'visibility_ring_signal.tsv')
    write(pd.concat(weight_table,ignore_index=True),TAB/'visibility_weights.tsv.gz')
    write(pd.DataFrame(errors,columns=['exposure','model','omitted','visibility','reason']),TAB/'visibility_unsupported.tsv')


if __name__=='__main__':
    d=inputs()
    support(d)
    compare(d)
