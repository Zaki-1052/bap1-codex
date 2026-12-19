# investigations/polycomb/code/forecast.py
"""Do candidate early and concurrent features partition H3K27me3 gain at similar H2AK119ub sites?"""
from branches import *
import warnings
from statsmodels.tools.sm_exceptions import PerfectSeparationWarning

# All increase with the nominated feature. Signs are those in the measurement's name.
SCORES=['e_me3_d','e_me3_c','k36me2_d','k36me3_d','k27me1_c','k27me1_d','z_c','e_z_c',
        'z_minus_zac','zub_d','ring_d','ring_c','f_me3_d','pc_d','e_pc_d','sum_d','hmc_d',
        'sum_c','hmc_c','rna_cov_change','atac_d','f_ub_d','ac_m','ub_d']
ADJUST_EXTRA=['e_ub_d','e_ac_d','e_ub_c','e_ac_c','pc_c','f_ac_c','f_ac_d','f_ub_d','f_ub_c']
PRE_SPEC={
   'e_me3_d':['early','joint','region'],
   'k36me2_d':['early','joint','region'],
   'k36me3_d':['early','joint','region'],
   'ring_d':['early','joint','region'],
   'ring_c':['early','joint','region'],
   'f_me3_d':['early','joint'],
   'z_c':['early','joint','region'],
   'e_z_c':['early','joint','region'],
   'zub_d':['early','joint','region'],
   'k27me1_c':['early','joint','region'],
   'k27me1_d':['early','joint','region'],
}
def design_forecast(d,mode,score):
    if mode=='raw':return pd.DataFrame(index=d.index)
    cov=U+AC+LOC
    if score in ['ac_m']:cov=U+LOC
    if score=='ub_d':cov=['lnwidth','ub_c']+AC+LOC
    if mode in ['early','joint','region']:cov=cov+ADJUST_EXTRA
    if mode in ['joint','region']:
        cov=cov+['e_me3_d','k36me2_d','pc_d','rna_cov_mean','rna_cov_change','atac_d','z_c','ring_c','k27me1_c']
    if mode=='region':cov=cov+['f_me3_d','f_me3_c']
    cov=list(dict.fromkeys(k for k in cov if k!=score))
    x=d[cov].astype(float).copy()
    for var in ['Fold','ub_c','ub_d','ac_c','ac_d','atac_c','e_me3_c','gc','lnref','lntss','pc_c','pc_d','f_me3_d']:
        if var in x:x[var+'_sq']=x[var]**2
    for k,v in [('ub_c','ub_d'),('ac_c','ac_d'),('ub_d','ac_d')]:
        if k in x and v in x:x[k+'_by_'+v]=x[k]*x[v]
    return pd.concat([x,pd.get_dummies(d.chrom,dtype=float,drop_first=True)],axis=1)

def pair_stats(hi,lo):
    """Collection-pair test. First and second halves are control and mutant; equal-length arrays."""
    L=np.log2(hi/lo)
    h=len(hi)//2
    assert len(hi)==len(lo)==h*2 and h>=2
    d=L[h:]-L[:h]
    se=d.std(ddof=1)/np.sqrt(h)
    effect=d.mean()
    bound=t.ppf(.975,h-1)*se
    return dict(ratioD=effect,ratio_se=se,ratio_low=effect-bound,ratio_high=effect+bound,positive=int(sum(d>0)),minimum=d.min(),maximum=d.max())

def direct(samples,y,hi,lo):
    x=y[samples].to_numpy(float)
    hu=hi@x;lu=lo@x
    assert np.isfinite(hu).all() and np.min(np.r_[hu,lu])>0
    return hu,lu

def source_matrix(d):
    col=tracknames('me3','ctrl')+tracknames('me3','mut')
    windows=['local','near','core','body']
    tbl={w:fetch('ub',w,columns=['row',*col]).set_index('row').loc[d.row].reset_index(drop=True) for w in windows}
    f=read_ring(use='all',fields=col).reindex(d.landmark).reset_index(drop=True)
    tbl['flank']=f
    np.testing.assert_allclose(np.diff(np.log2(1+tbl['local'][col].to_numpy(dtype='f8')).reshape(-1,2,4).mean(axis=2),axis=1)[:,0],
                               d.me3_d,atol=1.e-6)
    return col,tbl

def outcome_stats(samples,tables,selected,h,l):
    info=[];rows=[]
    contrasts={}
    for name,tbl in tables.items():
        high,low=direct(samples,tbl.loc[selected],h,l)
        mod=pair_stats(high,low)
        n=len(high)//2
        mod.update(window=name,ctrl_high=high[:n].mean(),mut_high=high[n:].mean(),ctrl_low=low[:n].mean(),mut_low=low[n:].mean())
        info.append(mod)
        contrasts[name]=(high,low)
        for s,m,o in zip(samples,high,low):
            rows.append(dict(window=name,track=s,upper=m,lower=o,log2contrast=np.log2(m/o)))
    x,y=contrasts['local'];u,v=contrasts['flank']
    info.append(dict(window='local_over_flank',**pair_stats(x/u,y/v)))
    return info,rows

def analyze(use,subset='main',scores=SCORES):
    d=test_frame(use,subset=subset)
    samples,tables=source_matrix(d)
    reports=[];samples_out=[];balance=[];support=[];effects=[];weights=[];unsupported=[]
    for score in scores:
        raw=d[score]
        floor,ceil=raw.quantile([.25,.75])
        above=raw>=ceil;below=raw<=floor
        assert not (above&below).any()
        chosen=above|below
        selected=np.flatnonzero(chosen)
        q=d[chosen].reset_index(drop=True)
        target=(q[score]>=ceil).to_numpy()
        for mode in ['raw','loc']+PRE_SPEC.get(score,[]):
            # Extreme subsets too well predicted by the matching variables have no common support.
            # Do not produce or silently substitute an alternative contrast in those cases.
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("error",PerfectSeparationWarning)
                    h,l,bal=weigh(target,design_forecast(q,mode,score))
            except (PerfectSeparationWarning,BalanceFailure) as exc:
                print("No overlap",score,mode,exc,flush=True)
                unsupported.append(dict(score=score,mode=mode,reason=str(exc)))
                continue
            meta=dict(score=score,mode=mode)
            supp=dict(**meta,n=len(d),score_n=int(raw.notna().sum()),n_upper=sum(target),n_lower=sum(~target),
                      lower_cut=floor,upper_cut=ceil,eff_upper=1/(h@h),eff_lower=1/(l@l),max_upper=h.max(),max_lower=l.max(),
                      score_upper=h@q[score],score_lower=l@q[score])
            support.append(supp)
            if len(bal):balance.append(bal.assign(**meta))
            weights.append(pd.DataFrame(dict(landmark=q.landmark,source=q[score],upper=target,w_high=h,w_low=l)).assign(**meta))
            result,lib=outcome_stats(samples,tables,selected,h,l)
            reports.extend([{**meta,**x} for x in result])
            samples_out.extend([{**meta,**x} for x in lib])
            effects.append(estimates(q,h,l,b=1200).assign(**meta))
        print(score,len(q),flush=True)
    tables={'unsupported':pd.DataFrame(unsupported,columns=['score','mode','reason']),'ratios':pd.DataFrame(reports),'samples':pd.DataFrame(samples_out),'support':pd.DataFrame(support),
            'effects':pd.concat(effects,ignore_index=True),'balance':pd.concat(balance,ignore_index=True),
            'weights':pd.concat(weights,ignore_index=True)}
    for nm,z in tables.items():
        ext='.tsv.gz' if nm in ['weights','balance'] else '.tsv'
        write(z,TAB/(f'forecast_{use}_{subset}_'+nm+ext))
    out=tables['ratios'].query('window=="local"')
    print(out.pivot(index='score',columns='mode',values='ratioD').round(3).to_string(),flush=True)
    print(out[out['mode'].eq('loc')][['score','ratioD','ratio_low','ratio_high','ctrl_high','mut_high','ctrl_low','mut_low']].round(3).to_string(index=False),flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('use',choices=['training','holdout','all'])
    parser.add_argument('--subset',choices=['main','distal','promoter','aclost','external'],default='main')
    args=parser.parse_args()
    analyze(args.use,args.subset,SCORES if args.subset=='main' else ['e_me3_d','k36me2_d','k36me3_d','ring_d','z_c','k27me1_c'])
