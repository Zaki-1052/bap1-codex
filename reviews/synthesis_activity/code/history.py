# research/reviews/synthesis_activity/code/history.py
"""Check whether a common sitewise flattening can yield each observed history contrast."""
from common import (O,AUDIT,AGE,load,labels,counts,per_million,prior_weights,scaled,clean8,
                    log_ratio,contrast,write)
from bounds import support,limits,constrained_lp
import numpy as np
import pandas as pd
from scipy import stats


def measured(y,a,b,m,meta):
    """Per-library bounds. Mutant values are used only after computing control limits."""
    assert len(m)==y.shape[1]
    observed = log_ratio(y,a,b)
    upper = observed.copy()
    lower = observed.copy()
    controls = m.genotype.eq('ctrl').to_numpy()
    for i in np.flatnonzero(controls):
        lower[i],upper[i] = limits(y[:,i],a,b)
    low_gap = lower[~controls].mean()-lower[controls].mean()
    high_gap = upper[~controls].mean()-upper[controls].mean()
    row = {**meta,'n_high':(a>0).sum(),'n_low':(b>0).sum(),'eff_high':1/(a@a),'eff_low':1/(b@b),
           'ctrl':observed[controls].mean(),'mut':observed[~controls].mean(),
           'effect':observed[~controls].mean()-observed[controls].mean(),
           'lo_bound':lower[controls].mean(),'hi_bound':upper[controls].mean(),
           'gap_lower':low_gap,'gap_upper':high_gap,
           'min_mut_minus_max_hi':observed[~controls].min()-upper[controls].max(),
           'max_mut_minus_min_lo':observed[~controls].max()-lower[controls].min()}
    return row,observed,lower,upper


def pooled(y,a,b,m,meta):
    rows=[]
    for label,index in [('all',np.arange(len(m))), *m.groupby('date').indices.items()]:
        iso = m.iloc[index]
        ct = iso.genotype.eq('ctrl').to_numpy()
        for kind,x in [('equal_library', y[:,index] / iso.total.to_numpy()),
                       ('pooled_read',y[:,index])]:
            ctrl = x[:,ct].mean(axis=1)
            mut = x[:,~ct].mean(axis=1)
            lo,hi = limits(ctrl,a,b)
            value = log_ratio(mut,a,b)
            rows.append({**meta,'date':label,'denominator':kind,'ctrl':log_ratio(ctrl,a,b),
                         'mut':value,'lo_bound':lo,'hi_bound':hi,
                         'gap_lower':value-lo,'gap_upper':value-hi})
    return rows


def compare(x,libs,weights):
    effects = []
    details = []
    pooled_limits = []
    fit = []
    checks = []
    jack = []
    for (target,model,c,h),(a0,b0) in weights.items():
        for age in AGE:
            m = libs[(libs.age==age)&(libs.mark=='ac')].copy()
            if c!=-1:
                m = m[labels(m)==1-c]
            m=m.reset_index(drop=True)
            y = counts(x,m)
            for subset,flag in [('original',np.ones(len(x),bool)),('extended_mask',clean8(x))]:
                a,b = scaled(a0*flag),scaled(b0*flag)
                meta = dict(target=target,model=model,c=c,h=h,age=age,subset=subset)
                point,obs,lo,hi = measured(y,a,b,m,meta)
                ctr = m.genotype.eq('ctrl').to_numpy()
                effects.append(point)
                for i,r in enumerate(m.itertuples()):
                    details.append({**meta,'sample':r.sample,'date':r.date,'genotype':r.genotype,
                                    'observed':obs[i], 'lo_bound': lo[i] if ctr[i] else np.nan,
                                    'hi_bound':hi[i] if ctr[i] else np.nan})
                if subset!='original': continue
                pooled_limits.extend(pooled(y,a,b,m,meta))
                if c!=-1: continue
                # Use a separate optimization per control. The resulting range includes any common curve.
                for kind,values in [('observed',obs),('gap_lower',lo),('gap_upper',hi)]:
                    fit.append({**meta,'parameter':kind,**contrast(values,m)})
                if target!='FrankPeaks' and model=='raw': continue
                for i in np.flatnonzero(ctr):
                    u=constrained_lp(*support(y[:,i],a,b))
                    err = np.max(np.abs(u-[lo[i],hi[i]]))
                    assert err<2.e-6,('LP disagreement',target,age,i,err)
                    checks.append({**meta,'sample':m.loc[i,'sample'],'lp_low':u[0],'lp_high':u[1],'max_diff':err})
                # Jackknife over whole autosomes with external class weights fixed then renormalized.
                for chrom in x.chrom.unique():
                    keep = x.chrom.to_numpy()!=chrom
                    u = measured(y,scaled(a*keep),scaled(b*keep),m,meta)[0]
                    jack.append({**u,'dropped':chrom})
    frame=write(effects,'history.tsv')
    write(details,'history_libraries.tsv')
    write(pooled_limits,'history_pooled.tsv')
    write(fit,'history_intervals.tsv')
    chk=write(checks,'history_check_lp.tsv')
    print('Largest departure from LP:',chk.max_diff.max())
    j=write(jack,'history_omit.tsv')
    summ=[]
    for (target,age),g in j.groupby(['target','age']):
        f=frame[(frame.subset=='original')&(frame.age==age)&(frame.target==target)&(frame.model==g.model.iloc[0])]
        assert len(f)==1 and len(g)==19
        for p in ['effect','gap_upper','gap_lower']:
            value=f[p].iloc[0]
            se=g[p].std(ddof=0)*np.sqrt(len(g)-1)
            half=stats.t.ppf(.975,len(g)-1)*se
            summ.append(dict(target=target,age=age,parameter=p,delta=value,se=se,lo=value-half,hi=value+half,
                             min_dropped=g[p].min(),max_dropped=g[p].max()))
    write(summ,'history_genomic.tsv')
    # Reproduce earlier observed ratios in the original cohort before considering any new result.
    lab = pd.read_csv(AUDIT/'estimates/library_values.tsv',sep='\t')
    old = lab[(lab['filter']=='unique')&(lab.estimator=='RoM')]
    z = pd.DataFrame(details)
    t = z[(z.c==-1)&(z.subset=='original')].copy()
    t['analysis']=np.where(t.target=='FrankPeaks','frank_late_early','history_'+t.model+'_'+t.target)
    same = t.merge(old,on=['sample','analysis'],validate='one_to_one')
    assert len(same)==len(t)
    np.testing.assert_allclose(same.value,same.observed,rtol=8.e-6,atol=1.e-7)
    print('Confirmed prior library values',len(same),'maximum deviation',abs(same.value-same.observed).max())
    cols=['target','model','age','c','h','ctrl','mut','effect','lo_bound','hi_bound','gap_lower','gap_upper','min_mut_minus_max_hi']
    print(frame[frame.subset=='original'][cols].round(4).to_string(index=False))
    return frame


def contexts(x,libs,weights):
    out=[]
    for (target,model,c,h),(a,b) in weights.items():
        if c!=-1: continue
        for age in AGE:
            for mark in ['ac','ub']:
                meta = dict(target=target,model=model,age=age,mark=mark)
                m=libs[(libs.age==age)&(libs.mark==mark)].reset_index(drop=True)
                n=counts(x,m)
                far = counts(x,m,True)
                items=[('center',n),('outer',far)]
                if mark=='ac':
                    items+=[('center_minus_outer_density',n-(1001/16000)*far)]
                for zone,mat in items:
                    ah=a@mat
                    bl=b@mat
                    if min(ah.min(),bl.min())<=0:
                        out.append({**meta,'zone':zone,'status':'nonpositive after subtraction'})
                        continue
                    v=np.log2(ah/bl)
                    out.append({**meta,'zone':zone,'status':'ok','ctrl':v[m.genotype=='ctrl'].mean(),
                                'mut':v[m.genotype=='mut'].mean(),**contrast(v,m)})
    print(write(out,'context.tsv').round(4).to_string(index=False))


if __name__ == '__main__':
    x,m=load()
    w=dict(prior_weights(x))
    compare(x,m,w)
    contexts(x,m,w)
