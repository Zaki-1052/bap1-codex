# investigations/acquisition/shortfall.py
"""Group-level age attenuation, individual pool comparisons and arithmetic contributions."""
from trajectory import *

TWO=['gain20','loss20']
MOLS=['total','mc','hmc']


def metrics(avg):
    # Ratio based on the total. Under a common linear lag for each form, the final two errors are zero.
    v=avg['total_normal']
    if np.any(np.abs(v)<1.):raise ValueError('weak age gradient')
    r=avg['total_mut_age']/v
    h={'missing_fraction':1-r,'difference_points':avg['total_mut_age']-v}
    for k in ['mc','hmc']:
        h[k+'_expected']=avg[k+'_normal']*r
        h[k+'_misfit']=avg[k+'_mut_age']-h[k+'_expected']
    for key in ['normal','mut_age','P12','adult','interaction','adult_ctrl','adult_mut','P12_ctrl','P12_mut']:
        h[key]=avg['total_'+key]
    for k in MOLS:
        for age in ['P12','adult']:
            for g in ['ctrl','mut']:
                h[f'{k}_{age}_{g}']=avg[f'{k}_{age}_{g}']
    return h


def subset(t,panel,group,unit):
    y=t[(t.panel==panel)&(t.group==group)&(t.unit==unit)]
    if len(y)==0:return None
    result=[]
    for e,a in FOLDS:
        p=y[(y.early==e)&(y.late==a)].set_index('chrom')
        if not len(p):return None
        w=p.reindex(AUTO,fill_value=0)
        cols=[k for k in w if k.startswith(('mc_','hmc_','total_')) or k in PAIR_KEYS or k in [
            'adult_trunc_loss','adult_trunc_gain','int_trunc_loss','int_trunc_gain','adult_down5','adult_up5']]
        s=jack_sum(w[cols].to_numpy())
        n=jack_sum(w[[unit]].to_numpy())
        if n.min()<1:return None
        g={k:r for k,r in zip(cols,(s/n).T)}
        g['n']=n.ravel()
        result.append(g)
    byfold={k:np.stack([r[k] for r in result]) for k in result[0]}
    return byfold


def report(record,label,vals):
    for key,z in vals.items():
        lo,hi=margins(z)
        record.append(dict(**label,measure=key,value=z[0],lo=lo,hi=hi))


def age(d):
    summary=[]
    for panel in ['primary','all','five_depth','visible','mostly_hidden','ten_CG','no_gain','no_ring_ub',
                  'ring_gain','ring_others','ub_gain','atac_gain','atac_loss']:
        for unit in UNIT if panel in ['primary','all'] else ['tiles']:
            h={}
            for group in ['gain10','loss10','gain20','loss20','gain30','loss30','early30','adult30']:
                z=subset(d,panel,group,unit)
                if z is None:continue
                h[group]=metrics({k:v.mean(0) for k,v in z.items()})
                report(summary,dict(panel=panel,unit=unit,group=group),h[group])
            for g,l in [('gain10','loss10'),('gain20','loss20'),('gain30','loss30'),('early30','adult30')]:
                if g not in h or l not in h:continue
                v={k:h[l][k]-h[g][k] for k in h[g]}
                v['point_asymmetry']=h[l]['difference_points']+h[g]['difference_points']
                report(summary,dict(panel=panel,unit=unit,group=l+'_minus_'+g),v)
    ret=pd.DataFrame(summary)
    write(ret,TAB/'shortfall.tsv',float_format='%.10g')
    print(ret.query("panel=='primary' and unit=='tiles' and measure in ['missing_fraction','point_asymmetry','hmc_misfit']").round(3).to_string(index=False))


def pool_comparison(d):
    rows=[]
    for group in [*TWO,'stable','early30','adult30']:
        z=subset(d,'primary',group,'tiles')
        for k in ['F','M']:
            for l in ['adult','P12']:
                key=l+'_'+k
                for ref in [1,2]:
                    target=[j for j,(e,a) in enumerate(FOLDS) if (a if l=='adult' else e)==ref]
                    vals=z[key][target,0]
                    # Opposite age discovery reference can differ, so average it out.
                    h=8*(l=='adult')+2*(k=='M')+2-ref
                    assert BIO.iloc[h].condition=='control' and BIO.iloc[h+4].condition=='mutant'
                    rows.append(dict(group=group,stage=l,sex=k,held=3-ref,ctrl=BIO.iloc[h].sample_id,mut=BIO.iloc[h+4].sample_id,
                                     delta=vals.mean(),min_split=vals.min(),max_split=vals.max()))
    t=pd.DataFrame(rows)
    ref=t[t.group=='gain20'].merge(t[t.group=='loss20'],on=['stage','sex','held','ctrl','mut'],validate='1:1')
    joint=ref[['stage','sex','held','ctrl','mut']].copy()
    joint['delta']=ref.delta_y-ref.delta_x
    joint['group']='loss20_minus_gain20'
    both=pd.concat([t,joint],ignore_index=True)
    write(both,TAB/'shortfall_pools.tsv',float_format='%.11g')
    print(both.loc[both.group.isin(TWO+['loss20_minus_gain20']),['group','sex','stage','held','delta']].round(3).to_string(index=False))


def contributions(d):
    out=[]
    for group in TWO+['early30','adult30']:
        base=subset(d,'primary',group,'tiles')
        for panel in ['ring_gain','ring_others','ub_gain','no_ring_ub','no_gain','atac_gain','atac_loss','ring_and_ub_gain']:
            z=subset(d,panel,group,'tiles')
            if z is None:continue
            frac=z['n']/base['n']
            fields={'window_fraction':frac}
            for k in ['total_adult','total_interaction','int_trunc_loss','int_trunc_gain','adult_down5','adult_up5']:
                fields[k+'_contribution']=frac*z[k]
                fields[k+'_fraction']=frac*z[k]/base[k]
            header=dict(panel=panel,denom='primary',group=group,n_min=z['n'][:,0].min(),n_max=z['n'][:,0].max(),
                       n_all_min=base['n'][:,0].min(),n_all_max=base['n'][:,0].max())
            report(out,header,{k:v.mean(0) for k,v in fields.items()})
    t=pd.DataFrame(out)
    write(t,TAB/'shortfall_contribution.tsv',float_format='%.10g')


if __name__=='__main__':
    raw=read(TAB/'trajectory_chrom.tsv.gz')
    age(raw)
    pool_comparison(raw)
    contributions(raw)
