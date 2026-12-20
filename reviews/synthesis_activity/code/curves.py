# research/reviews/synthesis_activity/code/curves.py
"""Control activity deciles, measured on collections disjoint from rank assignment."""
from common import (AGE,load,counts,per_million,clean8,contrast,write)
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar


def center_log(y):
    return np.log2(y)-np.log2(y).mean()


def fit_map(x,y):
    """Descriptors of the relationship between *bin means*, not a sitewise mechanistic fit.

    Each x or y vector has one value per left-out rank bin.
    """
    if min(x.min(),y.min())<=0:
        raise ValueError('nonpositive bin')
    x0,y0 = center_log(x),center_log(y)
    slope = (x0@y0)/(x0@x0)
    power = np.clip(slope,0,1)
    lx = x/np.exp2(np.log2(x).mean())
    def residual(p):
        return y0-center_log((1.-p)+p*lx)
    f = minimize_scalar(lambda p:np.sum(residual(p)**2),bounds=(0.,1.),method='bounded')
    if not f.success:
        raise RuntimeError(f.message)
    def rms(v):return float(np.sqrt(np.mean(v**2)))
    info=dict(slope=slope,retained=power,linear_share_at_typical=f.x,rmse_proportional=rms(y0-x0),
              rmse_power=rms(y0-power*x0),rmse_linear_background=rms(residual(f.x)))
    return info,power*x0,center_log((1.-f.x)+f.x*lx)


def ranks(x,k):
    # Keep ties together, including zeros. Mean ranks generate uneven counts.
    r=pd.Series(x).rank(pct=True,method='average').to_numpy()
    return np.clip(np.ceil(k*r).astype(int)-1,0,k-1)


def binned(data,gr,n):
    count=np.bincount(gr,minlength=n)
    assert (count>0).all()
    return np.column_stack([np.bincount(gr,weights=z,minlength=n)/count for z in data.T])


def run(x,m):
    bins = []
    estimates = []
    values = []
    curves = []
    for k in (10,):
        for panel in ['frank','lineage','frank_other','frank_active']:
            # The final class is selected solely on published external H3K27ac detection at both ages.
            site = {'frank':x.panel.eq('frank'),'lineage':x.panel.eq('lineage'),
                    'frank_other':x.panel.eq('frank')&(~x.label.isin(['Early','Late'])),
                    'frank_active':x.panel.eq('frank')&x.label.eq('Both')}[panel].to_numpy()
            for subset in ['original','extended_mask']:
                keep=site if subset=='original' else site&clean8(x)
                z=x.loc[keep]
                for age in AGE:
                    m0=m[m.age==age].reset_index(drop=True)
                    ac=m0[m0.mark=='ac']
                    for d in sorted(ac.date.unique()):
                        m_rank=ac[(ac.date!=d)&(ac.genotype=='ctrl')]
                        rank=per_million(z,m_rank).mean(axis=1)
                        group=ranks(rank,k)
                        count=np.bincount(group,minlength=k)
                        assert len(count)==k and count.min()>=100
                        # Exclude any H2AK119ub collection used to rank acetylation, not simply its matched index.
                        ac_t=ac[ac.date==d].reset_index(drop=True)
                        ub_t=m0[(m0.mark=='ub')&(~m0.date.isin(m_rank.date))].reset_index(drop=True)
                        assert len(set(m_rank.date) & set(ac_t.date))==0
                        assert len(set(m_rank.date) & set(ub_t.date))==0
                        md=dict(panel=panel,subset=subset,age=age,ac_hold=d,
                                rank_dates='|'.join(sorted(m_rank.date.unique())),k=k,n_sites=len(z),n_controls=len(m_rank))
                        for mark,mt in [('ac',ac_t),('ub',ub_t)]:
                            assert len(mt)>=2
                            ctl=mt.genotype.eq('ctrl').to_numpy()
                            assert ctl.sum()*2==len(ctl)
                            core=binned(per_million(z,mt),group,k)
                            far=binned(per_million(z,mt,True),group,k)
                            if mark=='ac':
                                reps=[('center',core),('flanks',far),('minus_flanks',core-(1001/16000)*far)]
                            else:
                                reps=[('center',core),('shoulders',far)]
                            for zone,signal in reps:
                                meta={**md,'mark':mark,'zone':zone}
                                ref=signal[:,ctl].mean(axis=1)
                                mut=signal[:,~ctl].mean(axis=1)
                                fold=np.full(k,np.nan)
                                fit_y=np.full(k,np.nan)
                                fit_bg=np.full(k,np.nan)
                                valid=(signal.min(axis=1)>0)
                                if valid.any():
                                    fold[valid]=np.log2(mut[valid]/ref[valid])
                                # Fit only H3K27ac. For local subtraction some low-intensity bins have no positive net signal.
                                if mark=='ac' and valid.sum()>=5:
                                    info,fit_y[valid],fit_bg[valid]=fit_map(ref[valid],mut[valid])
                                    curves.append({**meta,**info,'first_valid':np.flatnonzero(valid)[0]+1,
                                                   'n_valid':valid.sum(),'n_ctl_hold':ctl.sum()})
                                for j in range(k):
                                    bins.append({**meta,'bin':j+1,'n':count[j],'valid':valid[j],
                                                 'rank_cpm':rank[group==j].mean(),'ctrl_cpm':ref[j],'mut_cpm':mut[j],
                                                 'log_shift':fold[j],'shift_centered':fold[j]-np.nanmean(fold),
                                                 'pred_log_shift_power':fit_y[j]-center_log(ref[valid])[valid[:j].sum()] if valid[j] else np.nan,
                                                 'pred_log_shift_background':fit_bg[j]-center_log(ref[valid])[valid[:j].sum()] if valid[j] else np.nan,
                                                 'locations':'|'.join(mt.date.unique())})
                                    for i,row in enumerate(mt.itertuples()):
                                        values.append({**meta,'sample':row.sample,'bin':j+1,'n':count[j],
                                                       'genotype':row.genotype,'date':row.date,'mean_cpm':signal[j,i]})
                                for lo in [0,2,5]:
                                    low,high=signal[lo],signal[-1]
                                    if min(low.min(),high.min())<=0:
                                        estimates.append({**meta,'lo':lo+1,'hi':k,'status':'nonpositive_signal'})
                                        continue
                                    v=np.log2(high/low)
                                    estimates.append({**meta,'lo':lo+1,'hi':k,'status':'ok',
                                                      'ctrl':v[ctl].mean(),'mut':v[~ctl].mean(),
                                                      'delta':v[~ctl].mean()-v[ctl].mean(),
                                                      'n_ctl_hold':ctl.sum()})
    bd=write(bins,'deciles.tsv')
    ef=write(estimates,'rank_contrasts.tsv')
    lib=write(values,'decile_libraries.tsv.gz')
    fits=write(curves,'curve_fits.tsv')
    # Descriptive common-slope fit. Separate intercepts remove multiplicative offsets.
    common=[]
    for (panel,subset,zone),g in bd[(bd.mark=='ac')&bd.valid].groupby(['panel','subset','zone']):
        g=g.copy()
        g['x']=g.groupby(['age','ac_hold']).ctrl_cpm.transform(center_log)
        g['y']=g.groupby(['age','ac_hold']).mut_cpm.transform(center_log)
        u=g.groupby('age')
        both=(g.x@g.y)/(g.x@g.x)
        byage={a:(h.x@h.y)/(h.x@h.x) for a,h in u}
        for age,v in u:
            p=byage[age]
            outer=byage['adult' if age=='P12' else 'P12']
            zscore=lambda b:np.sqrt(np.mean((v.y-b*v.x)**2))
            common.append(dict(panel=panel,subset=subset,zone=zone,age=age,
                               ctrl_span_min=v.x.min(),ctrl_span_max=v.x.max(),slope_both=both,
                               slope=p,slope_opposite=outer,rmse_both=zscore(both),
                               rmse_age=zscore(p),rmse_transfer=zscore(outer),rmse_identity=zscore(1.)))
    shared=write(common,'common_slope.tsv')
    ms=(bd.subset=='original')&bd.panel.isin(['frank','lineage'])
    print('Held-out responses by control decile, equal rank-split averages')
    print(bd[ms & ((bd.mark.eq('ac')&bd.zone.eq('center')) | (bd.mark.eq('ub')&bd.zone.eq('shoulders')))].groupby(['panel','age','mark','bin'])[['ctrl_cpm','mut_cpm','log_shift','shift_centered']].mean().round(3).to_string())
    print(shared[shared.subset=='original'].round(3).to_string(index=False))
    print(fits[(fits.subset=='original')&(fits.zone=='center')].round(3).to_string(index=False))
    print(ef[(ef.subset=='original')&(ef.lo==1)].groupby(['panel','age','mark','zone']).delta.agg(['mean','min','max']).round(3).to_string())
    # Library-level age contrasts using each H3K27ac library only once (its collection held out).
    summary=[]
    for key,g in lib[lib.mark=='ac'].groupby(['panel','subset','age','zone']):
        y=g.pivot(index='sample',columns='bin',values='mean_cpm')
        meta=m.set_index('sample').loc[y.index]
        assert y.shape==(8 if key[2]=='P12' else 10,10)
        for lo in [1,3,6]:
            if y[[lo,k]].to_numpy().min()<=0:continue
            v=np.log2(y[k]/y[lo]).to_numpy()
            summary.append(dict(panel=key[0],subset=key[1],age=key[2],zone=key[3],low_bin=lo,high_bin=k,
                                **contrast(v,meta)))
    write(summary,'rank_library_intervals.tsv')


if __name__=='__main__':
    run(*load())
