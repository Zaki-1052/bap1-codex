# investigations/polycomb/code/precision_summary.py
"""Contrast H3K27me3 change with endpoint abundance. Keep masked, filtered and uncertain sites visible."""
from events import *
from pathlib import Path

def stage_data(stage,mode):
    active=read(TAB/f'raw_{stage}_active_{mode}.tsv.gz')
    s=read(TAB/f'raw_{stage}_samples.tsv')
    n=read(TAB/f'raw_{stage}_normalization.tsv').query('mode==@mode').reset_index(drop=True)
    assert s.key.equals(n.key) and s.condition.to_list()==['ctrl','mut']*4
    count=active[s.key].to_numpy(dtype='f8')
    out=active.drop(columns=s.key).copy()
    for gp in ('ctrl','mut'):
        z=count[:,s.condition==gp]
        out[gp+'_total']=z.sum(axis=1)
        out[gp+'_min']=z.min(axis=1)
        out[gp+'_max']=z.max(axis=1)
    primary=read(TAB/'joint_sites_all.tsv.gz')
    marked=primary.assign(joint=(primary.early==3)&(primary.k36==1))
    out=out.merge(marked[['landmark','joint','cross','cross_both','relative_new']],on='landmark',how='left',validate='1:1')
    out['primary']=out.joint.notna()
    assert out.primary.sum()==4752 and (out.primary&out.direction.ne('gain')).sum()==0
    out['peak']=out.epi_me3_mut&~out.epi_me3
    assert out.loc[out.primary,'peak'].eq(out.loc[out.primary,'relative_new']).all()
    out['new_site']=out.peak&out.primary
    assert out.new_site.sum()==54
    out['top']=out.joint.eq(True)
    assert out.top.sum()==694
    return out.drop(columns=['joint','relative_new']),s,n,count

def subgroups(d):
    return {'active':np.ones(len(d),bool),'active_gain':d.direction.eq('gain'),
        'active_nonsignificant':d.direction.eq('other'),'active_loss':d.direction.eq('loss'),
        'primary':d.primary,'primary_unique':d.primary&d.overlap.eq(0),'primary_held':d.primary&d.held,
        'primary_held_top':d.primary&d.held&d.top,'primary_held_rest':d.primary&d.held&~d.top,
        'primary_no_new_peak':d.primary&~d.new_site,'primary_new_peak':d.new_site,
        'primary_top':d.primary&d.top,'primary_rest':d.primary&~d.top}

def changes(d,z,count,n,scale,stage):
    y=d.merge(z[['landmark','logFC','PValue','FDR','fdr_twofold']],on='landmark',how='left',validate='1:1')
    good=y.logFC.notna()
    val=count/n[scale].to_numpy()*1e6
    pair=val[:,1::2]-val[:,::2]
    halves=pair.reshape(len(d),2,2).mean(axis=2)
    y['mean_ctrl']=val[:,::2].mean(axis=1)
    y['mean_mut']=val[:,1::2].mean(axis=1)
    y['cpm_diff']=y.mean_mut-y.mean_ctrl
    y['pos']=good&y.logFC.gt(0)
    y['neg']=good&y.logFC.lt(0)
    y['gain']=y.pos&y.FDR.lt(.05); y['loss']=y.neg&y.FDR.lt(.05)
    y['large_gain']=y.gain&y.fdr_twofold.lt(.05)
    y['large_loss']=y.loss&y.fdr_twofold.lt(.05)
    y['positive_both']=(halves>0).all(axis=1)
    y['negative_both']=(halves<0).all(axis=1)
    y['pairs_up']=(pair>0).sum(axis=1)
    y['all_up']=val[:,1::2].min(axis=1)>val[:,::2].max(axis=1)
    y['all_down']=val[:,1::2].max(axis=1)<val[:,::2].min(axis=1)
    y['agree']=(y.logFC*y['me3_d' if stage=='adult' else 'e_me3_d'])>0
    return y

def state(d,q,n,count):
    assert q.cutoff.nunique()==1 and q.reference.nunique()==1
    typ=q.reference.iloc[0]
    col='median_ref' if typ=='primary' else 'median_disjoint'
    vals=count/n[col].to_numpy()
    c=vals[:,::2]; v=vals[:,1::2]
    cutoff=q.cutoff.iloc[0]
    k=q[['landmark','level','FDR']].rename(columns={'FDR':'endpoint_fdr'})
    y=d.merge(k,on='landmark',how='left',validate='1:1')
    y['cutoff']=cutoff
    y['ref_ctrl']=c.mean(axis=1)
    y['ref_mut']=v.mean(axis=1)
    y['ref_mut_low4']=v.max(axis=1)<cutoff
    y['ref_mut_high4']=v.min(axis=1)>=cutoff
    y['ref_high']=y.ref_mut.ge(cutoff)
    y['ref_enter']=y.ref_ctrl.lt(cutoff)&y.ref_high
    y['ref_leave']=y.ref_ctrl.ge(cutoff)&~y.ref_high
    y['ref_enter_both']=((v.reshape(len(d),2,2).mean(axis=2)>=cutoff)&(c.reshape(len(d),2,2).mean(axis=2)<cutoff)).all(axis=1)
    y['below']=y.endpoint_fdr.lt(.05)&y.level.lt(cutoff)
    y['above']=y.endpoint_fdr.lt(.05)&y.level.gt(cutoff)
    y['uncertain']=y.endpoint_fdr.ge(.05)
    y['untested']=y.level.isna()
    assert (y[['below','above','uncertain','untested']].sum(axis=1)==1).all()
    for a,b in [('gain','below'),('large_gain','below'),('gain','above'),('negative_both','below'),('positive_both','below')]:
        y[f'{a}_{b}']=y[a]&y[b]
    return y

CHANGES=['pos','neg','gain','loss','large_gain','large_loss','positive_both','negative_both','all_up','all_down']
LEVELS=['ref_mut_low4','ref_mut_high4','ref_high','ref_enter','ref_leave','ref_enter_both','below','above','uncertain','untested',
        'gain_below','large_gain_below','gain_above','negative_both_below','positive_both_below']

def summarize(y,stage,fields):
    rows=[]
    for k,idx in subgroups(y).items():
        g=y[idx];v=g.logFC.notna()
        target='me3_d' if stage=='adult' else 'e_me3_d'
        a=dict(group=k,n=len(g),n_tested=v.sum(),n_overlap=g.overlap.gt(0).sum(),
            ctrl_median=g.ctrl_total.median(),mut_median=g.mut_total.median(),
            ctrl_zero=g.ctrl_total.eq(0).sum(),mut_zero=g.mut_total.eq(0).sum(),
            cpm_higher=g.cpm_diff.gt(0).sum(),pairs_higher_4=g.pairs_up.eq(4).sum(),
            lfc_p10=g.logFC.quantile(.1),lfc_med=g.logFC.median(),lfc_p90=g.logFC.quantile(.9),
            rho=st.spearmanr(g.loc[v,target],g.logFC[v]).statistic)
        if 'level' in g:
            a.update(cutoff=g.cutoff.iloc[0],median_ref_ctrl=g.ref_ctrl.median(),median_ref_mut=g.ref_mut.median(),
                     median_ref_diff=(g.ref_mut-g.ref_ctrl).median(),median_level=g.level.median())
        a.update({t:int(g[t].sum()) for t in fields})
        rows.append(a)
    return pd.DataFrame(rows)

def rates(y,keys):
    q=y[y.primary].copy()
    rows=[]
    for name,x in [('all',q),('holdout',q[q.held])]:
        for a in keys:
            row=compare(x,x.top,x[a],a,name)
            if row['events_case']==0 or row['events_other']==0:
                row['rr_lo']=row['rr_hi']=np.nan
            rows.append(row)
    return pd.DataFrame(rows)

def legacy(fp,stage):
    x=read(TAB/f'raw_{stage}_historic_map30.tsv.gz')
    out=[]
    for key,z in fp[fp.population=='historic'].groupby(['mode','scale','model','filter']):
        y=x.merge(z[['landmark','logFC','FDR','fdr_twofold']].rename(columns={'FDR':'testfdr'}),on='landmark',how='left',validate='1:1')
        for name,g in [('all',y),('gain',y[y.gain_summit])]:
            good=g.logFC.notna()
            clear=g.FDR.lt(.05)
            new=g.testfdr.lt(.05)
            agree=(g.logFC*g.Fold)>0
            out.append(dict(stage=stage,mode=key[0],scale=key[1],model=key[2],filter=key[3],group=name,
                            n=len(g),n_tested=good.sum(),n_original=clear.sum(),n_in_original_tested=(clear&good).sum(),
                            rho_original=st.spearmanr(g.logFC[good],g.Fold[good]).statistic,
                            n_positive=g.logFC.gt(0).sum(),n_up=(new&g.logFC.gt(0)).sum(),n_down=(new&g.logFC.lt(0)).sum(),
                            agree=(good&agree).sum(),agree_at_original=(clear&agree).sum(),both=(new&clear).sum(),
                            agree_at_both=(new&clear&agree).sum()))
    write(pd.DataFrame(out),TAB/f'raw_{stage}_historic_summary.tsv')

def execute(stage):
    seq=read(TAB/f'raw_{stage}_change.tsv.gz')
    endpoints=read(TAB/f'raw_{stage}_level.tsv.gz')
    if stage=='adult':legacy(seq,stage)
    desc=[];models=[];abundance=[];ratio=[]
    for mode in ['map30','unique']:
        d,s,n,count=stage_data(stage,mode)
        distinct=[]
        fp=seq[(seq.population=='active')&(seq['mode']==mode)]
        for (scale,m,f),z in fp.groupby(['scale','model','filter']):
            y=changes(d,z,count,n,scale,stage)
            desc.append(summarize(y,stage,CHANGES).assign(mode=mode,scale=scale,model=m,filter=f))
            if m=='date' and f=='pooled':
                distinct.append(y[['landmark','gain','loss','large_gain','positive_both','negative_both','logFC']].assign(mode=mode,scale=scale))
                ratio.append(rates(y,['gain','loss','large_gain','positive_both']).assign(mode=mode,scale=scale))
        models.extend(distinct)
        main=fp[(fp.scale=='depth')&(fp.model=='date')&(fp['filter']=='pooled')]
        y=changes(d,main,count,n,'depth',stage)
        for (ref,q),z in endpoints[endpoints['mode']==mode].groupby(['reference','quantile']):
            a=state(y,z,n,count)
            abundance.append(summarize(a,stage,CHANGES+LEVELS).assign(mode=mode,reference=ref,q=q))
            if ref=='primary' and q==.10:
                write(a,TAB/f'raw_{stage}_site_{mode}.tsv.gz',float_format='%.8g')
                ratio.append(rates(a,['ref_enter','ref_enter_both','above','below','ref_mut_low4','gain_below']).assign(mode=mode,scale='benchmark'))
    v=pd.concat(desc,ignore_index=True)
    w=pd.concat(abundance,ignore_index=True)
    write(v,TAB/f'raw_{stage}_change_summary.tsv')
    write(w,TAB/f'raw_{stage}_level_summary.tsv')
    write(pd.concat(ratio,ignore_index=True),TAB/f'raw_{stage}_rates.tsv')
    print(w.query("mode=='map30' and reference=='primary' and q==.1")[['group','n','n_tested','gain','loss','large_gain','below','above','uncertain','ref_enter','gain_below','median_ref_ctrl','median_ref_mut']].round(3).to_string(index=False))
    # Require the direction to survive all 8 normalization/count definitions. Rates keep the original denominators.
    c=pd.concat(models,ignore_index=True)
    assert not c.duplicated(['mode','scale','landmark']).any()
    assert c.groupby('landmark').size().eq(8).all()
    keys=['gain','loss','large_gain','positive_both','negative_both']
    sig=c.groupby('landmark')[keys].all().add_prefix('always_')
    any_sig=c.groupby('landmark')[keys].any().add_prefix('any_')
    comb=c.groupby('landmark').logFC.agg(['min','max']).join(sig).join(any_sig)
    obs=d.join(comb,on='landmark')
    obs['always_pos']=obs['min']>0; obs['always_neg']=obs['max']<0
    hh=[]
    for k,idx in subgroups(obs).items():
        g=obs[idx]
        hh.append(dict(group=k,n=len(g),**g[list(sig.columns)+list(any_sig.columns)+['always_pos','always_neg']].sum().to_dict()))
    write(obs,TAB/f'raw_{stage}_robust_sites.tsv.gz')
    print(pd.DataFrame(hh).round(3).to_string(index=False))
    write(pd.DataFrame(hh),TAB/f'raw_{stage}_robust_summary.tsv')

def interaction():
    seq=read(TAB/'raw_interaction.tsv.gz')
    a=read(TAB/'raw_early_site_map30.tsv.gz')
    b=read(TAB/'raw_adult_site_map30.tsv.gz')
    assert a.landmark.equals(b.landmark)
    rows=[]
    for (mode,scale),z in seq.groupby(['mode','scale']):
        y=b.merge(z[['landmark','logFC','FDR','fdr_twofold']].rename(
                columns={'logFC':'interaction','FDR':'q_age','fdr_twofold':'q_age2'}),on='landmark',validate='1:1',how='left')
        for k,ix in subgroups(y).items():
            g=y[ix]
            pos=g.interaction.gt(0);neg=g.interaction.lt(0)
            q=g.q_age.lt(.05);q2=g.q_age2.lt(.05)
            rows.append(dict(mode=mode,scale=scale,group=k,n=len(g),n_tested=g.interaction.notna().sum(),
                    increase=pos.sum(),decrease=neg.sum(),up=(pos&q).sum(),down=(neg&q).sum(),
                    up2=(pos&q2).sum(),down2=(neg&q2).sum(),p10=g.interaction.quantile(.1),
                    median=g.interaction.median(),p90=g.interaction.quantile(.9)))
        if mode=='map30' and scale=='depth':
            y=y[['landmark','chrom','center','primary','top','new_site','interaction','q_age','q_age2']]
            for age,df in [('early',a),('adult',b)]:
                keys=['logFC','FDR','ref_ctrl','ref_mut','gain','loss','positive_both','negative_both']
                y=y.join(df.set_index('landmark')[keys].add_prefix(age+'_'),on='landmark',validate='1:1')
            write(y,TAB/'raw_age_sites.tsv.gz')
    summary=pd.DataFrame(rows)
    print(summary[summary.group.isin(['active_gain','primary','primary_new_peak'])].round(3).to_string(index=False))
    write(summary,TAB/'raw_interaction_summary.tsv')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=['early','adult','interaction'])
    stage=p.parse_args().stage
    if stage=='interaction':interaction()
    else:execute(stage)
