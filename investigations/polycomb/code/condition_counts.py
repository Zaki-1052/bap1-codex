# investigations/polycomb/code/condition_counts.py
"""Rebalance K36 response comparisons on the exact individual fragment measurements and visibility."""
import argparse

import numpy as np
import pandas as pd

from helpers import TAB,read,write
from age_interaction import estimate
from me1_forecast import load_panel,signals,panels
from me1_condition import solve
from side_evidence import chromosome_draws,fixed_weights,population_contrast
from side_inference import intervals,signals as side_signals
from side_response import matched,prepare,assign,split_di,REGIONS
from coding_counts import roster

STAGES={'ac':['ac'],'dual':['ac','ub'],'triple':['ac','ub','me1']}
MODES=['map30','unique']
TAGS={'ac':'raw_ac','ub':'raw_ub','me1':'raw_me1'}


def coverage(d,side,r,mask):
    ref=mask[mask.panel.eq(side)&mask.region.eq(r)].set_index('key').loc[d.landmark]
    assert np.array_equal(ref.chrom,d.chrom)
    expected={'center':4001,'inner':2000,'near':8000,'outer':40000}[r]
    assert ref.bp.eq(expected).all()
    np.testing.assert_allclose(ref.hidden_fraction,ref.masked/expected,atol=1.e-8)
    return ref.hidden_fraction.to_numpy()


def centers(x,labels,mask):
    values={}
    fields={'visibility':pd.DataFrame({'hidden':coverage(x,'summit','center',mask)})}
    fields['visibility']['hidden_sq']=fields['visibility'].hidden**2
    for label in labels:
        s,n,y=signals(x,label,'map30')
        assert s.key.is_unique and np.min(y)>=0
        fields[label]=pd.DataFrame(np.column_stack([y,np.log2(y+.25)]),
                 columns=[f'{label}_{mode}_{k}' for mode in ['cpm','log'] for k in s.key])
    for mode in MODES:
        p,q=panels(x,mode)
        ids=q['early'].key.to_list()+q['adult'].key.to_list()
        values[mode]=(ids,np.column_stack([p['early'],p['adult']]))
    return fields,values


def flanks(x,labels,mask):
    fields={r:{} for r in REGIONS}
    observed={r:{} for r in REGIONS}
    for r in REGIONS:
        left=coverage(x,'left',r,mask)
        right=coverage(x,'right',r,mask)
        fields[r]['visibility']=pd.DataFrame(dict(hidden=right-left,hidden_sq=right**2-left**2))
    for label in labels:
        d=read(TAB/f'side_{label}_counts.tsv.gz')
        s=read(TAB/f'side_{label}_depth.tsv')
        ref=roster(label)
        assert s.key.equals(ref.key) and s.sha256.equals(ref.sha256)
        assert x.landmark.equals(d.landmark) and x.center.equals(d.center)
        for r in REGIONS:
            def cpm(side):
                z=d[[f'map30_{r}_{side}_{k}' for k in s.key]].to_numpy()
                return 1.e6*z/s.map30.to_numpy()
            a=cpm('left')
            b=cpm('right')
            # Equal mean signed differences in the raw signal and the log signal
            # force equality of both upper/lower group summaries in every library.
            features=np.column_stack([b-a,np.log2(b+.25)-np.log2(a+.25)])
            fields[r][label]=pd.DataFrame(features,columns=[
                 f'{label}_{mode}_{k}' for mode in ['cpm','log'] for k in s.key])
    for mode,names,measured,pseudo in side_signals('raw',x):
        if mode not in MODES:
            continue
        assert pseudo==.25
        for r in REGIONS:
            observed[r][mode]=(names,np.vstack([measured[r,'left'],measured[r,'right']]))
    return fields,observed


def arm_weights(x,r,k36,spec,cols):
    if r=='center':
        w,details,missing=solve(x,'original' if spec=='original' else spec,cols)
        if w is not None:
            for q in details:
                q.update(supported=True,held=q['reserved'],minimum_ess=min(q['ess_high'],q['ess_low']))
        return w,details,missing
    names=cols.columns.tolist()
    d=pd.concat([x,cols.add_prefix(f'{r}_side_')],axis=1)
    assert d.columns.is_unique and len(d)==len(x)
    w,records=assign(d,r,'k36me2',split_di(k36[r]),'local',.25,extra=names)
    good=[];bad=[]
    for q in records:
        if not q['supported']:
            bad.append(dict(tag=spec,split=q['split'],error=q['reason']))
        else:
            q.update(tag=spec,held=q['holdout'],minimum_ess=min(q['ess_left'],q['ess_right']))
            good.append(q)
    if w is not None and spec=='original':
        baseline=fixed_weights()[('complete',r)]
        np.testing.assert_allclose(w,baseline.loc[d.landmark,['left','right']],atol=1.e-8)
    return w,good,bad


def plan(labels):
    yield 'original',[]
    yield 'visibility',['visibility']
    yield 'ac',['visibility','ac']
    if 'ub' in labels:
        yield 'ub',['visibility','ub']
        yield 'ac_ub',['visibility','ac','ub']
    if 'me1' in labels:
        yield 'ac_ub_me1',['visibility','ac','ub','me1']


def balanced_arms(d,region,profiles,k36,labels):
    weights={};assignment=[];unsupported=[];balance=[];save=[]
    for spec,terms in plan(labels):
        cols=pd.concat([profiles[key] for key in terms],axis=1) if terms else pd.DataFrame(index=d.index)
        assert d.index.equals(cols.index) and cols.columns.is_unique
        fit,good,failed=arm_weights(d,region,k36,spec,cols)
        assert len(good)+len(failed)==36
        key=dict(region=region,adjust=spec,n_regions=len(d),n_features=len(cols.columns))
        for q in good:
            assignment.append({**key,**q})
        for q in failed:
            unsupported.append({**key,**q})
        if fit is None:
            print('no usable assignment',key,flush=True)
            continue
        weights[spec]=fit
        signed=(fit[:,0]-fit[:,1]) if region=='center' else (fit[:,1]-fit[:,0])
        for term,table in profiles.items():
            effect=signed@table.to_numpy()
            if term in terms:
                np.testing.assert_allclose(effect,0.,atol=1.e-6)
            for field,value in zip(table.columns,effect,strict=True):
                balance.append(dict(**key,term=term,matched=term in terms,variable=field,difference=value))
        save.append(pd.DataFrame(dict(region=region,adjust=spec,landmark=d.landmark,
                               first=fit[:,0],second=fit[:,1])))
        print(key,'supported',len(good),'minimum ESS',min(q['minimum_ess'] for q in good),
              'held contrast',np.mean([q['held'] for q in good]),flush=True)
    return weights,assignment,unsupported,balance,save


def tests(x,r,w,observed):
    rows=[];libraries=[]
    coordinates=x.chrom.to_numpy()
    if r!='center':
        coordinates=np.tile(coordinates,2)
    bootstrap=chromosome_draws(coordinates)
    for mode,(names,y) in observed.items():
        assert len(names)==16 and len(set(names))==16 and y.shape==(len(coordinates),16)
        for scale in ['ratio','meanlog']:
            base=None
            for scheme,v in w.items():
                if r!='center':
                    v=np.vstack([v,v[:,::-1]])
                h,l=v.T
                high=h@y;low=l@y
                a,b=population_contrast(y,h,l,bootstrap,scale,pseudo=.25)
                if scale=='ratio':
                    np.testing.assert_allclose(a,np.log2(high/low),atol=1.e-9)
                if scheme=='original':
                    base=(a,b)
                main=dict(region=r,adjust=scheme,mode=mode,summary=scale)
                assert base is not None and np.isfinite(a).all() and np.isfinite(b).all()
                for i,name in enumerate(names):
                    libraries.append(dict(**main,key=name,condition='ctrl' if i%8<4 else 'mut',
                             age='P12' if i<8 else 'adult',rep=i%4+1,high=high[i],low=low[i],contrast=a[i]))
                quantities=[('absolute',a,b)]
                if scheme!='original':
                    quantities.append(('minus_original',a-base[0],b-base[1]))
                for label,samples,draws in quantities:
                    test=estimate([samples[:8],samples[8:]])
                    ci=intervals(draws,'all')
                    rows.append(dict(**main,comparison=label,**test,**ci))
    return rows,libraries


def run(stage):
    labels=STAGES[stage]
    q=load_panel()
    d,_,k36=prepare(matched('primary'))
    assert len(q)==4752 and len(d)==4437 and d.landmark.isin(q.landmark).all()
    mask=read(TAB/'mask_units.tsv.gz')
    fields,signals_out=flanks(d,labels,mask)
    fields['center'],signals_out['center']=centers(q,labels,mask)
    support=[];failed=[];diagnostics=[];weights=[];effects=[];measurements=[]
    for r in ['center',*REGIONS]:
        x=q if r=='center' else d
        fit,a,b,c,w=balanced_arms(x,r,fields[r],k36,labels)
        support.extend(a);failed.extend(b);diagnostics.extend(c);weights.extend(w)
        result,sample=tests(x,r,fit,signals_out[r])
        effects.extend(result);measurements.extend(sample)
    prefix='condition_counts_'+stage+'_'
    estimates=pd.DataFrame(effects)
    details=pd.DataFrame(support)
    check=pd.DataFrame(diagnostics)
    errors=pd.DataFrame(failed)
    if errors.empty:
        errors=pd.DataFrame(columns=['region','adjust','n_regions','n_features','tag','split','error'])
    print(estimates.query("mode=='map30' and summary=='ratio' and comparison=='absolute'")[
        ['region','adjust','early','adult','interaction','low','high']].round(4).to_string(index=False))
    write(details,TAB/(prefix+'support.tsv.gz'))
    write(errors,TAB/(prefix+'unsupported.tsv'))
    write(check,TAB/(prefix+'balance.tsv.gz'))
    write(estimates,TAB/(prefix+'estimates.tsv'))
    write(pd.DataFrame(measurements),TAB/(prefix+'samples.tsv.gz'))
    write(pd.concat(weights,ignore_index=True),TAB/(prefix+'weights.tsv.gz'))


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('stage',choices=list(STAGES))
    run(a.parse_args().stage)
