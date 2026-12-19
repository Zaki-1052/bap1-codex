# investigations/polycomb/code/k36split.py
"""Check chromatin and RNA comparisons using independent replicate subsets for baseline, exposure and response."""
from forecast import *
from itertools import combinations
from scipy.stats import rankdata

RNA=R/'investigations/contacts/results/rna_bin_logcpm.tsv.gz'
RNA_LIB=[f'RNAseqLate{g}{i}' for g in ('Ctrl','Mut') for i in range(1,8)]
SPLIT_MARKS=['k36me2','k36me3']
COMP=['e_me3_d','e_me3_c','ub_c','ub_d','ac_c','ac_d','atac_c','atac_d','pc_c','pc_d','rna_cov_mean',
      'rna_cov_change','rna_near_100_change','me3_c','me3_m','me3_d','f_me3_d','focal_d','k36me2_d','k36me3_d',
      'k27me1_d','k27me1_c','z_c','z_d','zub_d','ring_c','ring_d','sum_c','sum_d','hmc_c','hmc_d','mc_d',
      'f_sum_d','f_hmc_d','f_k36me2_d','f_k36me3_d','n_hmc_d','n_sum_d','protein_body','cgi','lnref','lntss',
      'score','baseline','validation','other_baseline','rna_start','rna_test_c','rna_test_m','rna_test']
EXTEND=['rna_start','other_baseline','e_ub_c','e_ac_c','f_ub_c','f_ac_c','pc_c','k27me1_c','z_c']
REGION=['atac_d','pc_d','e_me3_d','e_ub_d','e_ac_d','f_me3_c','f_me3_d','f_ub_d','f_ac_d','f_k36me2_d','f_k36me3_d']
def rnamatrix(d):
    r=read(RNA)
    keys=pd.MultiIndex.from_arrays([d.chrom,d.center//25000*25000])
    y=r.set_index(['chrom','start']).reindex(keys)
    np.testing.assert_allclose(y.difference,d.rna_cov_change,atol=1e-8)
    return y[RNA_LIB].to_numpy().reshape(len(d),2,7)

def k36matrix(d,mark,add4=False):
    cols=tracknames(mark,'ctrl')+tracknames(mark,'mut')
    if add4:
        assert mark=='k36me2'
        cols=[f'adult_{mark}_{g}_main_{i}' for g in ('ctrl','mut') for i in range(1,7)]
    a=fetch('ub','local',columns=['row',*cols]).set_index('row').loc[d.row].to_numpy(dtype=float)
    m=np.log2(1+a).reshape(len(d),2,-1)
    if not add4:np.testing.assert_allclose(m[:,1].mean(axis=1)-m[:,0].mean(axis=1),d[mark+'_d'],atol=1e-6)
    return m

def specs(x,mode):
    if mode=='raw':return pd.DataFrame(index=x.index)
    s=design_forecast(x,'loc','k36me2_d')
    # Hold out a control track to define K36 level independently of the genotype contrast.
    add=['baseline']
    if mode in ['expression','region']:add+=EXTEND
    if mode=='region':add+=REGION
    for nm in add:
        s[nm]=x[nm].astype(float)
        if nm in ('rna_start','baseline','other_baseline','z_c'):s[nm+'_sq']=s[nm]**2
    return s

def splits(n):
    # Match pair IDs at each split. They denote library numbers, not proven litter pairs.
    for i in range(n):
        rem=np.delete(np.arange(n),i)
        for j in combinations(rem,2):
            validate=np.setdiff1d(rem,j)
            yield np.array(j),i,validate

def tie(d,y):
    out=[]
    for nm in y:
        v=y[nm].to_numpy(float)
        if (~np.isfinite(v)).any():
            missing=~np.isfinite(v)
            assert nm.startswith(('n_','f_'))
            out.append(dict(outcome=nm,n_missing=int(missing.sum())))
    return out

def weights_for(d,mark,m,other,rna,mode_list):
    # RNA controls 1,2,4 from three age/sex combinations used for matching only.
    fit=[0,1,3];held=[2,4,5,6]
    x=d.copy()
    x['rna_start']=rna[:,0,fit].mean(axis=1)
    x['rna_test_c']=rna[:,0,held].mean(axis=1)
    x['rna_test_m']=rna[:,1,held].mean(axis=1)
    x['rna_test']=x.rna_test_m-x.rna_test_c
    x['other_baseline']=other[:,0,:].mean(axis=1)
    details=[];effects=[];balances=[]
    accum={k:np.zeros((len(d),2)) for k in mode_list}
    ns={k:0 for k in mode_list}
    for ix,(select,b,validate) in enumerate(splits(m.shape[2])):
        x['score']=(m[:,1,select]-m[:,0,select]).mean(axis=1)
        x['baseline']=m[:,0,b]
        x['validation']=(m[:,1,validate]-m[:,0,validate]).mean(axis=1)
        lo,hi=x.score.quantile([.25,.75])
        keep=(x.score<=lo)|(x.score>=hi)
        q=x[keep].reset_index(drop=True)
        target=(q.score>=hi).to_numpy()
        t=q[COMP].to_numpy(dtype=float)
        valid=np.isfinite(t)
        tv=np.nan_to_num(t)
        for mode in mode_list:
            meta=dict(mark=mark,run=ix,mode=mode)
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("error",PerfectSeparationWarning)
                    a,c,bal=weigh(target,specs(q,mode))
            except (PerfectSeparationWarning,BalanceFailure) as e:
                details.append(dict(**meta,success=False,reason=str(e)))
                print("no support",meta,e,flush=True)
                continue
            details.append(dict(**meta,success=True,select=','.join(map(str,select)),baseline=b,validate=','.join(map(str,validate)),
                                n=len(x),n_upper=sum(target),n_lower=sum(~target),high_cut=hi,low_cut=lo,ess_high=1/(a@a),ess_low=1/(c@c),
                                max_high=max(a),max_low=max(c),worst_imbalance=bal.weighted_smd.abs().max() if len(bal) else np.nan))
            hs=a@tv/(a@valid)
            ls=c@tv/(c@valid)
            assert np.isfinite(hs).all() and np.isfinite(ls).all()
            effects.extend([{**meta,'outcome':k,'high':h,'low':l,'diff':h-l} for k,h,l in zip(COMP,hs,ls)])
            accum[mode][keep]+=np.c_[a,c]
            ns[mode]+=1
    for k in mode_list:
        if not ns[k]:raise ValueError((mark,k,'no support'))
        accum[k]/=ns[k]
        np.testing.assert_allclose(accum[k].sum(axis=0),[1,1])
    return pd.DataFrame(details),pd.DataFrame(effects),accum

def paired(v):
    n=len(v)
    h=v.mean()
    half=t.ppf(.975,n-1)*v.std(ddof=1)/np.sqrt(n)
    return dict(estimate=h,lower=h-half,upper=h+half,pairs=n,minimum=v.min(),maximum=v.max())

def check(d,main,use,mode_list):
    out=[];detail=[];weights=[];tests=[];sigs=[];chroms=[]
    rna=rnamatrix(d)
    k36={name:k36matrix(d,name) for name in SPLIT_MARKS}
    sample_names,panels=source_matrix(d)
    for mark in main:
        print("selection",mark,len(d),flush=True)
        a=k36[mark];b=k36[next(k for k in k36 if k!=mark)]
        detail_m,effects_m,accum=weights_for(d,mark,a,b,rna,mode_list)
        out.append(effects_m);detail.append(detail_m)
        for mode,(h,l) in [(k,v.T) for k,v in accum.items()]:
            info=dict(mark=mark,mode=mode)
            weights.append(pd.DataFrame(dict(landmark=d.landmark,w_high=h,w_low=l)).assign(**info))
            names,library=outcome_stats(sample_names,panels,d.index,h,l)
            tests.extend([{**info,'metric':k['window'],'endpoint':'H3K27me3','scale':'log2_high_over_low',
                         'estimate':k['ratioD'],'lower':k['ratio_low'],'upper':k['ratio_high'],'pairs':4,
                         'minimum':k['minimum'],'maximum':k['maximum']} for k in names])
            sigs.extend([{**info,'endpoint':'H3K27me3',**k} for k in library])
            for label,rs in [('all',list(range(7))),('held',[2,4,5,6])]:
                v=rna[:,:,rs]
                high=np.einsum('i,ijk->jk',h,v)
                low=np.einsum('i,ijk->jk',l,v)
                contrast=high-low
                tests.append(dict(**info,metric=label,endpoint='nuclear_RNA',scale='delta_log2_cpm',
                                  **paired(contrast[1]-contrast[0])))
                for s,m,n in zip([RNA_LIB[j+t] for t in (0,7) for j in rs],high.ravel(),low.ravel()):
                    sigs.append(dict(**info,endpoint='nuclear_RNA',window=label,track=s,upper=m,lower=n,log2contrast=m-n))
            chroms.append(estimates(d,h,l).assign(**info))
    return dict(splits=pd.concat(detail),effects=pd.concat(out),weights=pd.concat(weights),
                library=pd.DataFrame(tests),readouts=pd.DataFrame(sigs),chromosomes=pd.concat(chroms))
def run(use):
    d=test_frame(use)
    selected=check(d,SPLIT_MARKS,use,['loc','expression','region'])
    for k,tb in selected.items():
        ext='.tsv.gz' if k in ('weights','effects') else '.tsv'
        write(tb,TAB/f'k36_{use}_{k}{ext}')
    q=selected['effects']
    x=q[q.outcome.isin(['validation','me3_d','focal_d','k36me3_d','k36me2_d','rna_test','rna_test_c','pc_d','sum_d','hmc_d'])]
    print(x.pivot_table(index=['mark','mode'],columns='outcome',values='diff',aggfunc='mean').round(3).to_string())
    tests=selected['library']
    print(tests[tests.metric.isin(['local','held','local_over_flank'])].round(3).to_string(index=False))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('use',choices=['training','holdout','all'])
    run(ap.parse_args().use)
