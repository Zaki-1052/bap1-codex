# investigations/polycomb/code/k36_side_visibility.py
"""Do ranking-based age contrasts in matched summit flanks depend on depth?"""

import numpy as np
import pandas as pd

from helpers import AUTO,TAB,read,write
from k36_metrics import observation
from k36_visibility import WIDTH,TRIALS
from mask_effects import matrix
from mask_quantify import MODES,PANEL,position,source
from me1_within import delta,design,uncertainty,interaction
from side_evidence import chromosome_draws
from within_mask import summarize

SEED=62903
REGIONS=['inner','near','outer']
METRICS=['ratio','share','ordering']


def physical():
    roster,original=matrix('all')
    libraries=read(PANEL).set_index('run_accession').loc[roster.run].reset_index()
    assert len(roster)==16 and libraries.stage.equals(roster.stage)
    assert libraries.condition.equals(roster.condition)
    libraries['key']=roster.run
    old=read(TAB/'mask_units.tsv.gz').reset_index().set_index(['panel','region','key'])
    x=read(TAB/'mask_windows.tsv.gz')
    t=x[x.panel.isin(['left','right'])].copy().reset_index(drop=True)
    assert len(t)==4437*6 and not t.duplicated(['panel','region','key']).any()
    lookup=old.loc[pd.MultiIndex.from_frame(t[['panel','region','key']])]
    np.testing.assert_array_equal(t.bp,lookup.bp)
    np.testing.assert_array_equal(t.chrom,lookup.chrom)
    np.testing.assert_array_equal(t.end-t.start,t.bp)
    assert set(t.chrom)==set(AUTO)
    known={method:original[lookup['index'].to_numpy(),MODES.index(method),:] for method in ['hard','full']}
    return t,libraries,roster,known


def draw(t,meta,depth,known):
    smallest=int(depth[['hard','full']].min().min())
    offsets=t.chrom.str.removeprefix('chr').astype('i8').to_numpy()*WIDTH
    a=offsets+t.start.to_numpy()
    b=offsets+t.end.to_numpy()
    thinned={name:np.zeros((len(t),len(meta),TRIALS),dtype='i4') for name in ['hard','full']}
    checks=[]
    for idx,m in enumerate(meta.itertuples(index=False)):
        filename,proof=source(m)
        table=pd.read_parquet(filename,use_threads=False)
        assert len(table)==proof['posttrim']
        for j,label in enumerate(['hard','full']):
            u=position(table,label)
            eligible=u[u.outcome.eq(5)]
            ordered=np.sort(eligible.ch.to_numpy(dtype='i8')*WIDTH+eligible.mid.to_numpy())
            n=len(ordered)
            assert n==int(depth.at[idx,label])==proof[label+'_high'] and n>=smallest
            first,last=np.searchsorted(ordered,a),np.searchsorted(ordered,b)
            counts=last-first
            np.testing.assert_array_equal(counts,known[label][:,idx])
            for trial in range(TRIALS):
                rng=np.random.default_rng([SEED,int(m.run_accession[3:]),j,trial])
                keep=rng.choice(n,size=smallest,replace=False,shuffle=False)
                cum=np.zeros(n+1,dtype='i4')
                cum[keep+1]=1
                np.cumsum(cum,out=cum)
                assert cum[-1]==smallest
                signal=cum[last]-cum[first]
                assert np.all(signal>=0) and np.all(signal<=counts)
                if n==smallest:
                    np.testing.assert_array_equal(signal,counts)
                if trial==0:
                    direct=np.sort(ordered[keep])
                    np.testing.assert_array_equal(np.searchsorted(direct,b)-np.searchsorted(direct,a),signal)
                thinned[label][:,idx,trial]=signal
                checks.append(dict(run=m.run_accession,method=label,trial=trial,available=n,total=smallest,
                          intervals=len(t),expected_sum=counts.sum()*smallest/n,selected_sum=signal.sum(),
                          zero=int((signal==0).sum()),direct_check=trial==0))
        print('Checked',m.run_accession,'sampled depth',smallest,flush=True)
    write(pd.DataFrame(checks),TAB/'k36_side_visibility_draws.tsv')
    return thinned


def trials(w,left,right):
    assert left.shape==right.shape and left.shape[0]==4437 and left.shape[1] in [12,16]
    assert np.array_equal(w.shape,[len(left),2])
    x=w[:,0,None,None];y=w[:,1,None,None]
    total=left+right
    frac=np.divide(left,total,out=np.full(total.shape,.5),where=total>0)
    direction=np.where(left==right,.5,left>right)
    ratio=np.log2((left*x+right*y).sum(axis=0)/(left*y+right*x).sum(axis=0))
    return dict(ratio=ratio,share=100.*(x*frac+y*(1.-frac)).sum(axis=0),
                ordering=100.*(x*direction+y*(1.-direction)).sum(axis=0))


def summaries(values,meta,stamp):
    # Use the actual libraries as the units. The repeated random thinnings
    # produce a mean in each library and a range of trial estimates only.
    v,dist=values
    n_trial=v.shape[1]
    obs=v.mean(axis=1)
    records=[];individual=[];age=[];effects=[]
    assert meta.stage.eq('adult').sum()==8 and meta.stage.eq('P12').sum() in [4,8]
    for label,stage in [('early','P12'),('adult','adult')]:
        slice0=np.flatnonzero(meta.stage.eq(stage))
        s=meta.iloc[slice0].reset_index(drop=True)
        n_per=len(s)//2
        assert s.condition.tolist()==['ctrl']*n_per+['mut']*n_per
        q=obs[slice0]
        if dist is None:
            model=design(s)(q)
            h=uncertainty(model)
            fit=(dict(**model,low=model['estimate']-h,high=model['estimate']+h,
                  chr_low=np.nan,chr_high=np.nan),None,q,np.split(q,2))
        else:
            fit=summarize(q,dist[:,slice0],s)
        age.append(fit)
        effects.append(delta(v[slice0,:].T))
        individual.append(pd.DataFrame(dict(run=np.repeat(s.key.to_numpy(),n_trial),
           condition=np.repeat(s.condition.to_numpy(),n_trial),trial=np.tile(np.arange(n_trial),len(s)),
           score=v[slice0,:].ravel())).assign(**stamp,age=label))
    if dist is None:
        # The interaction code gets its genomic interval from aligned
        # draws. No genomic draw is used in the depth-only sensitivity.
        a,b=age
        variance=a[0]['variance']+b[0]['variance']
        df=variance**2/sum(z[0]['variance']**2/z[0]['df'] for z in age)
        estimate=b[0]['estimate']-a[0]['estimate']
        h=uncertainty(dict(variance=variance,df=df))
        diff=dict(estimate=estimate,variance=variance,df=df,low=estimate-h,high=estimate+h,
                  chr_low=np.nan,chr_high=np.nan)
    else:
        diff=interaction(*age)
    effects.append(effects[1]-effects[0])
    for label,info,scores in zip(['early','adult','adult_minus_early'],[age[0][0],age[1][0],diff],effects,strict=True):
        np.testing.assert_allclose(info['estimate'],scores.mean(),atol=1.e-9)
        records.append(dict(**stamp,age=label,n_trials=n_trial,trial_min=scores.min(),trial_max=scores.max(),**info))
    return records,individual


def difference(a,b):
    x=a[0]-b[0]
    dist=None if a[1] is None or b[1] is None else a[1]-b[1]
    return x,dist


def main():
    t,meta,depth,observed=physical()
    thinned=draw(t,meta,depth,observed)
    reference=read(TAB/'mask_shares_effects.tsv')
    weights=read(TAB/'k36_metrics_flanks_weights.tsv.gz')
    coordinates=read(TAB/'side_measures.tsv.gz')
    fn=chromosome_draws(coordinates.chrom.to_numpy())
    ids=pd.Index(coordinates.landmark)
    assert len(ids)==4437 and ids.is_unique
    rows=[];samples=[]
    for region in REGIONS:
        sides=[]
        for name in ['left','right']:
            q=t[(t.panel==name)&(t.region==region)].copy()
            q['index']=q.index
            s=q.set_index('key').loc[ids]
            np.testing.assert_array_equal(coordinates.chrom,s.chrom)
            sides.append(s['index'].to_numpy())
        profiles={}
        for method in ['hard','full']:
            for driver in ['usual','rank']:
                z=weights[(weights.population=='all')&(weights.driver==driver)&(weights.baseline==driver)&
                          (weights.region==region)].set_index('landmark').loc[ids]
                w=z[['left','right']].to_numpy()
                np.testing.assert_allclose(w.sum(axis=0),.5)
                direct=[observed[method][k].astype('f8') for k in sides]
                boot=observation(w,direct,fn)
                once=trials(w,*[a[:,:,None] for a in direct])
                rerun=trials(w,*[thinned[method][k] for k in sides])
                for metric in METRICS:
                    np.testing.assert_allclose(once[metric][:,0],boot[metric][0],atol=1.e-8)
                    profiles[metric,method,driver,'observed']=(once[metric],boot[metric][1])
                    profiles[metric,method,driver,'equal_depth']=(rerun[metric],None)
        for metric in METRICS:
            for method in ['hard','full']:
                for level in ['observed','equal_depth']:
                    profiles[metric,method,'rank_minus_usual',level]=difference(
                        profiles[metric,method,'rank',level],profiles[metric,method,'usual',level])
            for driver in ['usual','rank','rank_minus_usual']:
                for level in ['observed','equal_depth']:
                    profiles[metric,'full_minus_hard',driver,level]=difference(
                        profiles[metric,'full',driver,level],profiles[metric,'hard',driver,level])
                for method in ['hard','full']:
                    profiles[metric,method,driver,'thin_minus_observed']=difference(
                        profiles[metric,method,driver,'equal_depth'],profiles[metric,method,driver,'observed'])
        for (metric,method,driver,level),values in profiles.items():
            stamp=dict(region=region,method=method,driver=driver,metric=metric,depth=level)
            result,raw=summaries(values,meta,stamp)
            if metric=='share' and driver=='usual' and level=='observed':
                old=reference[(reference.region==region)&(reference.scheme=='complete')&
                         (reference['subset']=='all')&(reference.method==method)].set_index('age')
                for r in result:
                    np.testing.assert_allclose(r['estimate'],old.loc[r['age'],'estimate'],atol=1.e-8)
            rows.extend(result)
            samples.extend(raw)
        print('Assessed',region,'summaries',len(rows),flush=True)
    z=pd.DataFrame(rows)
    write(z,TAB/'k36_side_visibility_effects.tsv')
    write(pd.concat(samples,ignore_index=True),TAB/'k36_side_visibility_samples.tsv.gz')
    print(z[(z.age=='adult_minus_early')&(z.driver=='rank')&(z.method!='full_minus_hard')&
            (z.depth!='thin_minus_observed')][['region','metric','method','depth','estimate','low',
           'high','trial_min','trial_max']].round(4).to_string(index=False))


if __name__=='__main__':
    main()
