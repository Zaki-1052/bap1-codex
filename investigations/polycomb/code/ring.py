# investigations/polycomb/code/ring.py
"""Distinguish the number of RING1B responders from their influence on aggregate counts."""
from raw_stats import *
from events import compare

SIMPLE=['Fold','ub_c','ac_c','ac_d','lnref','lntss','e_me3_c','atac_c']
BASE=SIMPLE+['pc_c','k36me2_c','k27me1_c','z_c','ub_d','gc']

def normalized(samples,stats,calc,mode):
    assert samples.key.to_list()==[f'Ring1B{c}{k}' for c in ['ctrl','mut'] for k in range(1,5)]
    return calc[mode+'_local']*1e6/stats[mode].to_numpy()

def raw_data():
    d=classify(calibrated(test_frame('all'),'all')[0],'holdout').reset_index(drop=True)
    assert len(d)==4752
    assert d.relative_new.eq(d.epi_me3_mut).all() and d.relative_new.sum()==54
    samples,stats,calc=matrices('ring',d)
    assert np.array_equal(samples.rep.eq(4),samples.role.eq('earlier_batch'))
    vals={k:normalized(samples,stats,calc,k) for k in PRIMARY}
    c=vals['map30']
    d['earlier_ctrl']=np.log2(c[:,3]+.25)
    d['primary_ctrl']=np.log2(c[:,:3]+.25).mean(axis=1)
    d['earlier_mut']=np.log2(c[:,7]+.25)
    d['primary_mut']=np.log2(c[:,4:7]+.25).mean(axis=1)
    for tag,v in vals.items():
        a=v[:,:3];b=v[:,4:7]
        d[tag+'_C']=a.mean(axis=1);d[tag+'_M']=b.mean(axis=1)
        d[tag+'_LFC']=np.log2((b.mean(axis=1)+.25)/(a.mean(axis=1)+.25))
        d[tag+'_plus']=d[tag+'_M'].gt(d[tag+'_C'])
        d[tag+'_minus']=d[tag+'_M'].lt(d[tag+'_C'])
        d[tag+'_all_positive']=b.min(axis=1)>a.max(axis=1)
        d[tag+'_all_negative']=b.max(axis=1)<a.min(axis=1)
        d[tag+'_earlier_gain']=v[:,7]>v[:,3]
        d[tag+'_both_positive']=d[tag+'_plus']&d[tag+'_earlier_gain']
        d[tag+'_both_negative']=d[tag+'_minus']&(v[:,7]<v[:,3])
        d[tag+'_both_strict']=d[tag+'_all_positive']&d[tag+'_earlier_gain']
    return d,vals

def overlap_ledger(d):
    mask=d.relative_new.to_numpy()
    m=d.loc[mask]
    p=point(m)
    i,j=find_overlaps(p,bed(PATHS['epi_me3_mut'])).T
    assert len(i)==len(m)==len(np.unique(j))==54
    ring=read(OUT/'ring.tsv.gz')
    a=ring[ring.clean].copy().reset_index(drop=True)
    assert (a.FDR.lt(.05)&a.Fold.gt(0)).eq(a.direction.eq('gain')).all()
    metadata=read(TAB/'events_all_annotations.tsv.gz').set_index('landmark',verify_integrity=True).reindex(d.landmark)
    for label in ['nearest_name','nearest_type','all_name','all_gene_type','coding_body_names']:
        d[label]=metadata[label].to_numpy()
    rows=[]
    for width in [1,4001]:
        x=center_window(d,width)
        i,j=find_overlaps(x,a).T
        lbl='exact' if width==1 else 'window'
        for k in ['gain','loss','other']:
            d[lbl+'_ring_'+k]=overlap_mask(x,a[a.direction.eq(k)])
        if width==1:
            assert d.exact_ring_gain.equals(d.ring_gain) and d.exact_ring_loss.equals(d.ring_loss)
        eq=d.iloc[i][['landmark','chrom','center','relative_new','ring_d','map30_LFC','me3_d','early','k36']].reset_index(drop=True)
        match=pd.concat([eq,a.iloc[j][['start','end','center','source_row','Fold','FDR','direction']].reset_index(drop=True).add_prefix('ring_')],axis=1)
        write(match,TAB/f'ring_overlap_{lbl}.tsv.gz')
        for k in ['gain','loss','other']:
            e=match[match.ring_direction.eq(k)]
            for scope,sel in [('all',np.ones(len(e),bool)),('new',e.relative_new),('rest',~e.relative_new)]:
                y=e[sel]
                rows.append([scope,width,k,len(y),y.landmark.nunique(),y.ring_source_row.nunique(),
                             int((a.direction==k).sum()),int((ring.direction==k).sum())])
    write(pd.DataFrame(rows,columns=['group','window','direction','pairs','n_summits','n_ring_peaks','clean_ring_peaks','all_ring_peaks']),TAB/'ring_peak_denominators.tsv')
    copies=d[['landmark','chrom','center','all_name','all_gene_type','nearest_name','nearest_type','coding_body_names','relative_new','early','k36',
              'cross','ref_ctrl','ref_mut','me3_d','e_me3_d','k36me2_d','ac_d','ub_d','ring_c','ring_m','ring_d','ring_touched','ring_gain','ring_loss',
              'window_ring_gain','window_ring_loss','earlier_ctrl','earlier_mut','primary_ctrl','primary_mut']+
             [k for k in d if k.startswith(('map30_','unique_','short_','mono_','long_'))]].copy()
    write(copies,TAB/'ring_site_support.tsv.gz')
    write(copies[copies.relative_new].sort_values('map30_LFC',ascending=False),TAB/'ring_new_sites.tsv')
    return d

def influence(d,x):
    sel=d.relative_new
    m=x[:,[0,1,2,4,5,6]]
    frac=m/m[sel].sum(axis=0)
    z=d.loc[sel,['landmark','chrom','center','nearest_name','map30_LFC']].copy()
    z['ctrl_frac']=frac[sel,:3].mean(axis=1)
    z['mut_frac']=frac[sel,3:].mean(axis=1)
    z['weighted_signal']=m[sel].mean(axis=1)
    # Recompute relative genotype effects after omitting each acquired summit, preserving the comparison set.
    leave=[]
    base=np.log2(m[sel].mean(axis=0)/m[~sel].mean(axis=0))
    delta=ci(base,True)['estimate']
    for idx in z.index:
        r=sel.to_numpy()&(d.index.to_numpy()!=idx)
        score=np.log2(m[r].mean(axis=0)/m[~sel].mean(axis=0))
        leave.append(ci(score,True)['estimate'])
    z['drop_effect']=leave
    z['influence']=delta-z.drop_effect
    write(z.sort_values('influence',ascending=False),TAB/'ring_influence.tsv')
    return z

def summary(d):
    base=d.relative_new
    counts=[]
    flags=['ring_touched','ring_gain','ring_loss','window_ring_gain','window_ring_loss',
       'map30_plus','map30_minus','map30_earlier_gain','map30_both_positive','map30_both_negative','map30_all_positive',
       'map30_all_negative','map30_both_strict','unique_plus','unique_all_positive','unique_both_strict','short_plus','mono_plus','long_plus']
    for group,sel in [('primary',d.relative_new),('external_threshold',d.cross),('top5',d.me3_d.ge(d.me3_d.quantile(.95))),
                       ('joint',d.early.eq(3)&d.k36.eq(1))]:
        for response in flags:
            counts.append(compare(d,sel,d[response],response,group))
    for k in ('ring_gain','ring_loss'):
        q=d[d.ring_touched]
        counts.append(compare(q,q.relative_new,q[k],k,'touched_only'))
    for k in ('ring_gain','map30_plus','map30_both_strict'):
        q=d[d.chrom.ne('chr9')]
        counts.append(compare(q,q.relative_new,q[k],k,'without_chr9'))
    r=pd.DataFrame(counts)
    # A chromosome resample cannot supply a nondegenerate relative-risk interval when one group never had an event.
    zero=r.events_case.eq(0)|r.events_other.eq(0)
    r.loc[zero,['rr_lo','rr_hi']]=np.nan
    write(r,TAB/'ring_rates.tsv')
    print(r.query("subset=='primary'")[['endpoint','events_case','n_case','events_other','n_other','rr','rr_lo','rr_hi']].round(3).to_string(index=False))
    stats=[]
    for k in ['ring_c','ring_m','ring_d','map30_C','map30_M','map30_LFC','unique_LFC','short_LFC','mono_LFC','long_LFC']:
        for tag,select in [('new',base),('rest',~base)]:
            vals=d.loc[select,k]
            stats.append([k,tag,len(vals),vals.mean(),*vals.quantile([.1,.25,.5,.75,.9])])
    write(pd.DataFrame(stats,columns=['measure','group','n','mean','q10','q25','median','q75','q90']),TAB/'ring_distribution.tsv')

def balance(d,baseline):
    fields={'unweighted':[],'simple':SIMPLE,'context':BASE,
            'plot_control':BASE+['ring_c'],'raw_control':BASE+['primary_ctrl'],
            'other_control':BASE+['earlier_ctrl'],'other_control_sq':BASE+['earlier_ctrl','earlier_sq']}
    u=d.copy()
    u['earlier_sq']=u.earlier_ctrl**2
    # The three sets that hold one primary pair aside are sensitivity analyses with overlapping training libraries.
    for n in range(3):
        u[f'left_out_{n}']=np.log2(np.delete(baseline[:,:3],n,axis=1)+.25).mean(axis=1)
        fields[f'left_out_{n}']=BASE+[f'left_out_{n}']
    weights={};support=[];save=[]
    for name,cols in fields.items():
        a,b,z=weigh(u.relative_new,u[cols])
        q=['earlier_ctrl','primary_ctrl','ring_c','me3_c','e_me3_d','k36me2_d','ub_c','ub_d','ac_c','ac_d','atac_c','pc_c']
        raw=u[q].to_numpy()
        info={k+'_diff':v for k,v in zip(q,(a-b)@raw)}
        support.append(dict(model=name,k=len(cols),ess_new=1/(a@a),ess_rest=1/(b@b),max_new=a.max(),max_rest=b.max(),
            max_abs_smd=z.weighted_smd.abs().max() if len(z) else 0.,**info))
        weights[name]=(a,b)
        save.append(pd.DataFrame(dict(landmark=d.landmark,model=name,w_new=a,w_rest=b)))
    return weights,pd.DataFrame(support),pd.concat(save,ignore_index=True)

def aggregate(m,w,name,t):
    new,rest=w
    if t=='mean':
        a=np.log2((new@m)/(rest@m))
    elif t=='median':
        assert name=='unweighted'
        a=np.log2(np.median(m[new>0],axis=0)/np.median(m[rest>0],axis=0))
    elif t=='logmean':
        a=(new-rest)@np.log2(m+.25)
    else:raise ValueError(t)
    assert np.isfinite(a).all()
    return a

def estimates(d,vals,z):
    fit,support,raw=balance(d,vals['map30'])
    write(support,TAB/'ring_match_support.tsv')
    write(raw,TAB/'ring_weights.tsv.gz')
    rows=[];libs=[]
    omit={'all':np.ones(len(d),bool)}
    for chrom in AUTO:omit['without_'+chrom]=d.chrom.ne(chrom).to_numpy()
    for k in [1,2,5,10]:
        for key in ['influence','weighted_signal']:
            drop=z.nlargest(k,key).index
            omit[key+f'_minus_{k}']=~d.index.isin(drop)
    # Exclude nearby sites using the same control-acetylation representative as the main event audit.
    keep=d.assign(tile=d.center//25000).sort_values(['ac_c','center'],ascending=[False,True]).drop_duplicates(['chrom','tile'])
    omit['one_per_bin']=d.index.isin(keep.index)
    for mode,m in vals.items():
        for name,w in fit.items():
            for subset,valid in omit.items():
                if subset!='all' and (mode not in ['map30','unique'] or name not in ['unweighted','other_control']):continue
                # Omissions here assess influence on the original weighted fit, without relearning weights.
                wt=[u*valid/(u@valid) for u in w]
                choices=['mean','logmean']
                if name=='unweighted' and mode=='map30':choices+=['median','cap95','cap99','cap995']
                for metric in choices:
                    if metric.startswith('cap'):
                        cut={'cap95':.95,'cap99':.99,'cap995':.995}[metric]
                        capped=np.minimum(m,np.quantile(m[valid],cut,axis=0))
                        ratio=aggregate(capped,wt,name,'mean')
                    else:ratio=aggregate(m,wt,name,metric)
                    rec=dict(mode=mode,adjustment=name,scope=subset,measure=metric,
                             n_new=(wt[0]>0).sum(),n_rest=(wt[1]>0).sum(),
                             ess_new=1/(wt[0]@wt[0]),ess_rest=1/(wt[1]@wt[1]))
                    if name.startswith('left_out_'):
                        k=int(name[-1])
                        est=ratio[k+4]-ratio[k]
                        rows.append(dict(**rec,estimate=est,low=np.nan,high=np.nan,cross_min=np.nan,
                                         earlier=np.nan,welch_low=np.nan,welch_high=np.nan))
                        continue
                    primary=ratio[[0,1,2,4,5,6]]
                    welch=ci(primary,False)
                    rows.append(dict(**rec,**ci(primary,True),welch_low=welch['low'],welch_high=welch['high'],
                                     cross_min=primary[3:].min()-primary[:3].max(),earlier=ratio[7]-ratio[3]))
                    if subset=='all':
                        for k,r in enumerate(ratio):libs.append(dict(**rec,rep=k%4+1,condition='ctrl' if k<4 else 'mut',log2_ratio=r))
    v=pd.DataFrame(rows)
    original=read(TAB/'fragment_effects_ring.tsv.gz')
    for model,old in [('unweighted','acquired'),('simple','acquired_simple'),('plot_control','acquired_expanded')]:
        row=v[(v['mode']=='map30')&(v.measure=='mean')&(v.scope=='all')&(v.adjustment==model)].iloc[0]
        target=original[(original['mode']=='map30')&(original.region=='local')&(original.group==old)&(original.cohort=='primary')].iloc[0]
        np.testing.assert_allclose(row.estimate,target.estimate,atol=1e-7)
    write(v,TAB/'ring_robustness.tsv.gz')
    write(pd.DataFrame(libs),TAB/'ring_effect_libraries.tsv.gz')
    print(v[(v['mode']=='map30')&v.scope.eq('all')][['adjustment','measure','n_new','ess_new','estimate','low','high','welch_low','welch_high','earlier']].round(3).to_string(index=False))
if __name__=='__main__':
    table,values=raw_data()
    table=overlap_ledger(table)
    summary(table)
    z=influence(table,values['map30'])
    estimates(table,values,z)
