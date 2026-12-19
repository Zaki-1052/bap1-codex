# investigations/polycomb/code/ring_rates.py
"""Separate the chance of a strong RING1B response from the amount of signal contributed by a few sites."""
from ring import *
import sys

def attach(d):
    # Assay call, new consensus and raw evidence are related but distinct.
    x=read(TAB/'ring_site_support.tsv.gz').set_index('landmark').loc[d.landmark].reset_index()
    assert np.array_equal(x.relative_new,d.relative_new) and np.array_equal(x.ring_gain,d.ring_gain)
    for col in ['map30_LFC','map30_plus','map30_minus','map30_both_positive','map30_all_positive','map30_both_strict',
                'unique_both_strict','unique_plus','map30_all_negative','earlier_ctrl','primary_ctrl','primary_mut']:
        d[col]=x[col].to_numpy()
    d['confirmed']=d.ring_gain&d.map30_both_strict
    d['positive_plot']=d.ring_d.gt(0)
    d['no_test']=~d.ring_touched
    d['balanced']=d.primary_mut-d.primary_ctrl
    d['recurring']=d.map30_both_strict&d.unique_both_strict
    d['reproducible']=d.ring_gain&d.recurring
    d['adjacent_ctrl']=overlap_mask(center_window(d,20001),bed(PATHS['epi_me3']))
    d['lnrefmut']=np.log2(d.ref_mut+.025)
    d['lnrefctrl']=np.log2(d.ref_ctrl+.025)
    return d

def risk(d,model):
    if model=='raw':x=d[[]]
    elif model=='simple':x=d[SIMPLE]
    elif model=='context':x=d[BASE]
    elif model=='independent_ctrl':x=d[BASE+['earlier_ctrl']]
    elif model=='baseline_me3':x=d[BASE+['earlier_ctrl','me3_c']]
    elif model=='plus_K36':x=d[BASE+['earlier_ctrl','me3_c','k36me2_d','e_me3_d']]
    elif model=='control_only':x=d[['atac_c','ub_c','ac_c','e_me3_c','me3_c','k36me2_c','earlier_ctrl','lnref','lntss','gc','pc_c']]
    else:raise ValueError(model)
    a,b,z=weigh(d.relative_new,x)
    cols=['ring_gain','map30_both_strict','recurring','confirmed','reproducible','map30_plus','map30_minus','map30_all_negative',
          'positive_plot','ring_d','balanced','earlier_ctrl','primary_ctrl','me3_c','k36me2_d','e_me3_d']
    rows=[]
    for name in cols:
        y=d[name].to_numpy(float)
        h=a@y;l=b@y
        binary=d[name].dtype==bool
        case=d.relative_new
        rows.append(dict(model=model,feature=name,n_new=case.sum(),n_rest=(~case).sum(),
            n_positive_new=y[case].sum() if binary else np.nan,n_positive_rest=y[~case].sum() if binary else np.nan,
            ess_new=1/(a@a),ess_rest=1/(b@b),max_smd=z.weighted_smd.abs().max() if len(z) else 0.,
            new=h,rest=l,effect=h-l,relative=h/l if l>0 and binary else np.nan))
    return pd.DataFrame(rows)

def assess_match(d):
    records=[]
    for model in ['raw','simple','context','independent_ctrl','baseline_me3','plus_K36','control_only']:
        full=risk(d,model)
        other=[]
        for chrom in AUTO:
            r=risk(d[d.chrom!=chrom],model)
            assert r.feature.equals(full.feature)
            other.append(r)
        for key in ['effect','relative']:
            vals=np.stack([q[key].to_numpy() for q in other])
            usable=np.isfinite(vals).all(axis=0)
            if key=='relative':
                usable&=(vals>0).all(axis=0)
            v=vals[:,usable]
            full.loc[usable,key+'_min']=v.min(axis=0)
            full.loc[usable,key+'_max']=v.max(axis=0)
            m=full.loc[usable,key].to_numpy()
            if key=='relative':v,m=np.log(v),np.log(m)
            sd=np.sqrt(((v-v.mean(axis=0))**2).sum(axis=0)*(len(v)-1)/len(v))
            r=st.t.ppf(.975,len(v)-1)*sd
            low=m-r;high=m+r
            if key=='relative':low,high=np.exp(low),np.exp(high)
            full.loc[usable,key+'_low']=low
            full.loc[usable,key+'_high']=high
        records.append(full)
        print(model, full[full.feature.eq('ring_gain')][['n_positive_new','n_positive_rest','ess_new','ess_rest','new','rest','relative','relative_low','relative_high']].round(4).to_string(index=False))
    z=pd.concat(records,ignore_index=True)
    write(z,TAB/'ring_matched.tsv')

def unweighted(d):
    labels=dict(new=d.relative_new,reference_cross=d.cross,high_me3=d.me3_d.gt(1),
                joint=d.early.eq(3)&d.k36.eq(1))
    masks={'all':np.ones(len(d),dtype=bool),'no_chr9':d.chrom.ne('chr9'),'isolated_from_control':~d.adjacent_ctrl,
           'retained_ac':d.epi_ac_mut,'lost_ac':~d.epi_ac_mut,'no_CGI':~d.cgi,'distal':d.tss_dist.gt(2000)&~d.cgi}
    a=d.assign(tile=d.center//25000).sort_values(['ac_c','center'],ascending=[False,True]).drop_duplicates(['chrom','tile'])
    masks['one_per_25k']=d.index.isin(a.index)
    rows=[];stats=[]
    for tag,keep in masks.items():
        y=d[keep]
        for label,case in labels.items():
            if label!='new' and tag!='all':continue
            for key in ['confirmed','reproducible','ring_gain','ring_loss','map30_both_strict','recurring','ring_touched','map30_plus','map30_minus','positive_plot','epi_ac_mut','ac_loss']:
                out=compare(y,case[keep],y[key],key,tag)
                out['exposure']=label
                # A nonparametric chromosome bootstrap cannot estimate positive uncertainty for zero observed events.
                if not min(out['events_case'],out['events_other']):
                    out['rr_lo']=out['rr_hi']=np.nan
                rows.append(out)
    estimates=pd.DataFrame(rows)
    write(estimates,TAB/'ring_overlap_sensitivity.tsv')
    ref=read(TAB/'joint_references_all.tsv')
    p10=ref[(ref.group=='reference')&ref['quantile'].eq(.1)].threshold.item()
    split=[0,.025,.05,.10,.25,p10,1,np.inf]
    for group,mask in [('all',np.ones(len(d),bool)),('new',d.relative_new),('other',~d.relative_new)]:
        z=d[mask]
        for k,g in z.groupby(pd.cut(z.ref_mut,split,right=False),observed=True):
            stats.append(dict(group=group,low=k.left,high=k.right,n=len(g),n_chrom=g.chrom.nunique(),n_gain=g.ring_gain.sum(),n_loss=g.ring_loss.sum(),
                n_untested=g.no_test.sum(),concurrent=g.reproducible.sum(),complete_order=g.map30_both_strict.sum(),positive=g.map30_plus.sum(),
                median_d=g.map30_LFC.median(),median_plot=g.ring_d.median(),med_me3=g.me3_d.median(),med_ac=g.ac_d.median(),ac_mutant_peak=g.epi_ac_mut.sum()))
    q=pd.DataFrame(stats)
    write(q,TAB/'ring_gradient.tsv')
    print(q[q.group.eq('all')].round(3).to_string(index=False))
    print(estimates[(estimates.exposure=='new')&estimates.subset.eq('all')][['endpoint','events_case','n_case','events_other','n_other','rr','rr_lo','rr_hi']].round(3).to_string(index=False))
    keep=d.relative_new|d.ring_gain
    fields=['landmark','chrom','center','relative_new','ref_ctrl','ref_mut','cross','epi_ac_mut','ac_loss','ub_d','ac_d','atac_d','e_me3_d','me3_d',
            'k36me2_d','k36me3_d','pc_d','mc_d','hmc_d','sum_d','ring_c','ring_m','ring_d','ring_touched','ring_gain','ring_loss','map30_both_strict',
            'map30_plus','map30_minus','unique_both_strict','reproducible','adjacent_ctrl']
    save=d.loc[keep,fields].copy()
    meta=read(TAB/'events_all_annotations.tsv.gz')[['landmark','nearest_name','nearest_type','all_name','all_gene_type']]
    write(save.merge(meta,on='landmark',validate='one_to_one').sort_values(['chrom','center']),TAB/'ring_events.tsv')
if __name__=='__main__':
    d=classify(calibrated(test_frame('all'),'all')[0],'holdout').reset_index(drop=True)
    d=attach(d)
    unweighted(d)
    assess_match(d)
