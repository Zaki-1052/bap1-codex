# investigations/polycomb/code/joint.py
"""Combine early H3K27me3 and adult H3K36me2 differences, and calibrate against reference peaks."""
from forecast import *
from external_response import assign

def reference_summary(use):
    r=read(TAB/'late_reference.tsv.gz')
    # Keep the fixed reference distribution from discovery chromosomes for every comparison.
    # The reference is a historical normal peak set. Magnitudes are library-relative.
    s=r[~r.held]
    cols=tracknames('me3','ctrl')+tracknames('me3','mut')
    ctrl=s[cols[:4]].to_numpy(dtype=float)
    mut=s[cols[4:]].to_numpy(dtype=float)
    med=np.r_[np.median(ctrl,axis=0),np.median(mut,axis=0)]
    assert np.all(med>0)
    ref=ctrl/med[:4]
    groups={'reference':np.ones(len(s),bool),'double_reference':s.also_P60.to_numpy()&~s.active_reference.to_numpy()}
    rows=[]
    for name,group in groups.items():
        v=ref[group].mean(axis=1)
        for cut in [.05,.1,.25,.5]:
            rows.append(dict(group=name,n=len(v),quantile=cut,threshold=np.quantile(v,cut)))
    ref_cut=pd.DataFrame(rows)
    return med,ref_cut,cols

def calibrated(d,use):
    med,ref,cols=reference_summary(use)
    raw=fetch('ub','local',columns=['row',*cols]).set_index('row').loc[d.row]
    z=raw[cols].to_numpy(dtype=float)/med
    q=d.copy()
    for tag,y in [('ctrl',z[:,:4]),('mut',z[:,4:])]:
        q['ref_'+tag]=y.mean(axis=1)
        q['ref_'+tag+'_a']=y[:,:2].mean(axis=1)
        q['ref_'+tag+'_b']=y[:,2:].mean(axis=1)
    q['ref_diff']=q.ref_mut-q.ref_ctrl
    bench=ref[(ref.group=='reference')&ref['quantile'].eq(.1)].threshold.item()
    q['cross']=q.ref_ctrl.lt(bench)&q.ref_mut.ge(bench)
    q['cross_both']=q.ref_ctrl_a.lt(bench)&q.ref_mut_a.ge(bench)&q.ref_ctrl_b.lt(bench)&q.ref_mut_b.ge(bench)
    q['relative_new']=q.epi_me3_mut&~q.epi_me3
    q['old_obs']=q.historic_Fold.notna()
    q['old_gains']=q.historic_Fold.gt(0)&q.historic_FDR.lt(.05)
    q['old_losses']=q.historic_Fold.lt(0)&q.historic_FDR.lt(.05)
    q['GT1']=q.me3_d.gt(1)
    q['GT05']=q.me3_d.gt(.5)
    q['positive_both']=q.me3_a_d.gt(0)&q.me3_b_d.gt(0)
    q['negative_both']=q.me3_a_d.lt(0)&q.me3_b_d.lt(0)
    return q,ref,pd.DataFrame(dict(track=cols,reference_median=med))

def group_stats(g,ref):
    a=g.me3_d.to_numpy()
    return dict(n=len(g),positive=int((a>0).sum()),negative=int((a<0).sum()),GT05=int((a>.5).sum()),
             GT1=int((a>1).sum()),LTn05=int((a<-.5).sum()),both_positive=int(g.positive_both.sum()),
             both_negative=int(g.negative_both.sum()),cross=int(g.cross.sum()),cross_both=int(g.cross_both.sum()),
             consensus_control=int(g.epi_me3.sum()),consensus_mutant=int(g.epi_me3_mut.sum()),
             consensus_new=int(g.relative_new.sum()),n_within_old=int(g.old_obs.sum()),
             positive_call_at_old=int(g.old_gains.sum()),negative_call_at_old=int(g.old_losses.sum()),
             q10=np.quantile(a,.10),median=np.median(a),q90=np.quantile(a,.90),avg=np.mean(a),
             med_ctrl=g.ref_ctrl.median(),med_mut=g.ref_mut.median(),med_gain=g.ref_diff.median(),
             ref_avg_ctrl=g.ref_ctrl.mean(),ref_avg_mut=g.ref_mut.mean(),ref_avg_change=g.ref_diff.mean(),
             P12_mean=g.e_me3_d.mean(),k36me2_mean=g.k36me2_d.mean(),rna=g.rna_cov_change.mean(),pc=g.pc_d.mean(),
             Fold=g.Fold.mean(),ac=g.ac_d.mean(),sum_change=g.sum_d.mean(),bodyshare=g.protein_body.mean(),
             promoter=(g.tss_dist<=2000).mean())

def summarize(d,r,groups):
    rows=[];freq=[]
    for label,g in groups.items():
        if not len(g):continue
        rows.append(dict(group=label,**group_stats(g,r)))
        for z in r.itertuples():
            x=z.threshold
            freq.append(dict(group=label,reference=z.group,q=z.quantile,cut=x,n=len(g),ctrl=int(g.ref_ctrl.ge(x).sum()),
                 mutant=int(g.ref_mut.ge(x).sum()),new=int((g.ref_mut.ge(x)&g.ref_ctrl.lt(x)).sum()),
                 reversal=int((g.ref_mut.lt(x)&g.ref_ctrl.ge(x)).sum())))
    return pd.DataFrame(rows),pd.DataFrame(freq)

def classify(d,use):
    f=TAB/'joint_thresholds.tsv'
    if use=='training':
        cut=d[['e_me3_d','k36me2_d']].quantile([1/3,2/3])
        write(cut.rename_axis('prob').reset_index(),f)
    vals=read(f)
    for which,k in [('early','e_me3_d'),('k36','k36me2_d')]:
        d[which]=np.searchsorted(vals[k],d[k])+1
    return d

def changes(d,use):
    samples,raw=source_matrix(d)
    # Compare opposite corners alone, then K36 at each early extreme and the early split in each K36 extreme.
    combos={'combined':((3,1),(1,3)),'K36_at_early_high':((3,1),(3,3)),'K36_at_early_low':((1,1),(1,3)),
            'early_at_K36_low':((3,1),(1,1)),'early_at_K36_high':((3,3),(1,3))}
    summary=[];support=[];bal=[];readouts=[];trace=[];ratio=[];uncertainty=[]
    for label,(top,bottom) in combos.items():
        hi=d.early.eq(top[0])&d.k36.eq(top[1]);lo=d.early.eq(bottom[0])&d.k36.eq(bottom[1])
        selected=hi|lo
        x=d[selected].reset_index(drop=True)
        y=hi[selected].to_numpy()
        for mode in ['raw','basic','loc','history']:
            key=dict(test=label,mode=mode)
            if mode=='basic':
                design0=x[['Fold','ub_c','ub_d','ac_c','ac_d','lntss','lnref','gc','e_me3_c','atac_c']].astype(float)
            elif mode=='history':
                design0=design_forecast(x,'early','e_me3_d')
            else:
                design0=design_forecast(x,mode,'e_me3_d')
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter('error',PerfectSeparationWarning)
                    w,l,report=weigh(y,design0)
            except (PerfectSeparationWarning,BalanceFailure) as exc:
                support.append(dict(**key,success=False,reason=str(exc),n_high=y.sum(),n_low=(~y).sum()))
                continue
            support.append(dict(**key,success=True,reason='',n_high=y.sum(),n_low=(~y).sum(),
                   ess_high=1/(w@w),ess_low=1/(l@l),max_high=w.max(),max_low=l.max()))
            if len(report):bal.append(report.assign(**key))
            t,z=outcome_stats(samples,raw,np.flatnonzero(selected),w,l)
            ratio.extend([{**key,**v} for v in t])
            readouts.extend([{**key,**v} for v in z])
            trace.append(pd.DataFrame(dict(**key,landmark=x.landmark,w_high=w,w_low=l)))
            uncertainty.append(estimates(x,w,l).assign(**key))
            keep=x.old_obs
            for prop in ['GT1','GT05','positive_both','negative_both','cross','cross_both','relative_new','old_gains','old_losses','ref_ctrl','ref_mut',
                         'ref_diff','P7_range','P12_range','P21_range']:
                ii=keep if prop.startswith('old_') else x[prop].notna()
                if w[ii].sum()==0 or l[ii].sum()==0:continue
                h1=np.average(x.loc[ii,prop],weights=w[ii])
                h0=np.average(x.loc[ii,prop],weights=l[ii])
                summary.append(dict(**key,feature=prop,n_hi=int((y&ii).sum()),n_lo=int((~y&ii).sum()),upper=h1,lower=h0,difference=h1-h0))
    return dict(effects=pd.concat(uncertainty),ratio=pd.DataFrame(ratio),samples=pd.DataFrame(readouts),
                summary=pd.DataFrame(summary),balance=pd.concat(bal),weights=pd.concat(trace),support=pd.DataFrame(support))
def main(use):
    d=assign(test_frame(use))
    q,r,med=calibrated(d,use)
    q=classify(q,use)
    a=read_panel(use=use)
    broad,_,_=calibrated(a,use)
    masks={'active_U':(broad.epi_ac & broad.direction.eq('gain')),'all_U':broad.direction.eq('gain'),
           'active_other':broad.epi_ac & broad.direction.eq('other'),'active_down':broad.epi_ac & broad.direction.eq('loss'),
           'nonactive_U':~broad.epi_ac&broad.direction.eq('gain')}
    subset={k:broad[v] for k,v in masks.items()}
    subset.update({'primary':q,'primary_ac_loss':q[q.ac_loss],'primary_distal':q[(q.tss_dist>2000)&~q.cgi],
                   'primary_promoter':q[q.tss_dist<=2000]})
    for (e,k),w in q.groupby(['early','k36']):
        subset[f'early{e}_k36{k}']=w
    counts,bench=summarize(q,r,subset)
    write(r,TAB/f'joint_references_{use}.tsv')
    write(med,TAB/f'joint_medians_{use}.tsv')
    write(counts,TAB/f'joint_groups_{use}.tsv')
    write(bench,TAB/f'joint_levels_{use}.tsv')
    print(counts[['group','n','positive','GT05','GT1','consensus_new','cross','med_ctrl','med_mut','avg','rna']].round(3).to_string(index=False))
    extra=['landmark','chrom','center','early','k36','me3_d','e_me3_d','k36me2_d','ub_d','ac_d','rna_cov_change','pc_d',
           'ref_ctrl','ref_mut','cross','cross_both','relative_new','old_obs','old_gains','old_losses','Fold','P21_range','P7_range']
    write(q[extra],TAB/f'joint_sites_{use}.tsv.gz',float_format='%.8g')
    outcome=changes(q,use)
    for name,tab in outcome.items():
        write(tab,TAB/f'joint_{name}_{use}.tsv.gz')
    print(outcome['ratio'].query('window=="local"')[['test','mode','ratioD','ratio_low','ratio_high']].round(3).to_string(index=False))
    # Direct additive versus interaction model at all eligible loci.
    q['product']=q.e_me3_d*q.k36me2_d
    fs={k:list(v) for k,v in sets().items() if k in ('begin','all','core')}
    for nm in ('begin','core','all'):
        fs[nm+'_two']=list(dict.fromkeys(fs[nm]+['e_me3_d','k36me2_d']))
        fs[nm+'_two_product']=fs[nm+'_two']+['product']
    if use=='holdout':
        train=test_frame('training')
        train['product']=train.e_me3_d*train.k36me2_d
        fit,chrom,pred=grouped_analysis(train,fs,['me3_d','focal_d'],test=q)
    else:
        fit,chrom,pred=grouped_analysis(q,fs,['me3_d','focal_d'])
    write(fit,TAB/f'joint_model_{use}.tsv')
    write(chrom,TAB/f'joint_model_chrom_{use}.tsv')
    print(fit[fit.outcome=='me3_d'].round(4).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('use',choices=['training','holdout','all'])
    main(p.parse_args().use)
