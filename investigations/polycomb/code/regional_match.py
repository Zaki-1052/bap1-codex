# investigations/polycomb/code/regional_match.py
"""Compare active sites in developing H3K27me3 neighborhoods using independent normal GC trajectories."""
from regional_measures import *
from raw_stats import ci

TEST=['outer_P21mP7','outer_P21mP7_no_shared','outer_P21mP7_IP','outer_P21mP7_input',
      'outer_P21mP7_A','outer_P21mP7_B','outer_P21mP12','outer_P21mP12_IP',
      'outer_P21','outer_P7','outer_gap_P21','outer_gap_P21mP7',
      'center_P21','center_P21mP7','near_P21mP7','near_P21','near_gap_P21','near_gap_P21mP7']
ASSAYS=[('adult','me3'),('P12','me3'),('adult','ac'),('adult','ub'),('adult','k36me2'),('adult','ring')]
EFFECT=['Fold','ub_c','ub_d','ac_c','ac_d','atac_c','atac_d','pc_c','pc_d','rna_cov_change','e_me3_c','e_me3_d',
        'me3_c','me3_d','sum_c','sum_d','hmc_d','k36me2_d','ring_gain','relative_new','cross','cross_both',
        'center_P7','center_P21','center_P21mP7','near_P21','outer_P7','outer_P21','outer_P21mP7',
        'outer_P21mP7_input','outer_P21mP7_A','outer_P21mP7_B','center_P21mP7_ac','center_P21mP7_k36',
        'outer_gc','outer_cpg','outer_focal_me3_d','near_focal_me3_d','center_me3_d','outer_me3_d']

def data():
    d=matched('primary')
    v=read(TAB/'regional_age_sites.tsv.gz').set_index('landmark').loc[d.landmark]
    d=d.join(v[['outer_gc','outer_cpg','outer_P7_corrected_no_shared']].rename(
            columns={'outer_P7_corrected_no_shared':'outer_P21mP7_no_shared'}),on='landmark',validate='1:1')
    a=grid.fetch_data(d,grid.LAB,['zero','center','near','outer','distant','far'])
    return d,{k:grid.pooled(a,k) for k in ['zero','center','near','outer','distant','far']}

def design0(x,method):
    if method=='unadjusted':return pd.DataFrame(index=x.index)
    sel=design_forecast(x,'loc','external')
    if method=='local':return sel
    if method in ['regional','trajectory','full','baseline_A','baseline_B']:
        for k in ('outer_gc','outer_cpg','pc_c','outer_ub_c','outer_ub_d','outer_ac_c','outer_ac_d',
                  'outer_atac_c','outer_P21mP7_input','center_P21mP7_input'):
            sel[k]=x[k]
    if method in ['trajectory','full','baseline_A','baseline_B']:
        for k in ('center_P7','center_P21','center_P7_ac','center_P21_ac'):
            sel[k]=x[k]
    if method=='full':
        for k in ('e_me3_d','k36me2_d','e_ub_c','e_ub_d','e_ac_c','e_ac_d','rna_cov_change','pc_d'):
            sel[k]=x[k]
    if method in ['baseline_A','baseline_B']:
        tab=method[-1]
        for k in ('center_me3_c','near_me3_c','outer_me3_c'):
            sel[k]=x[k+'_'+tab]
    return sel

def effects(x,p):
    chrom,index=np.unique(x.chrom.to_numpy(),return_inverse=True)
    boot=np.random.default_rng(59725).multinomial(len(chrom),np.ones(len(chrom))/len(chrom),size=3000)
    vals=x[EFFECT].to_numpy(dtype=float)
    assert np.isfinite(vals).all()
    block=np.empty((2,len(chrom),len(EFFECT)))
    samples=[];points=[]
    for i,w in enumerate(p):
        w_ch=np.bincount(index,weights=w,minlength=len(chrom))
        den=boot@w_ch
        block[i]=0.
        np.add.at(block[i],index,vals*w[:,None])
        estimates=boot@block[i]
        samples.append(np.divide(estimates,den[:,None],out=np.full_like(estimates,np.nan),where=den[:,None]>0))
        points.append(w@vals)
    lo,hi=np.nanquantile(samples[0]-samples[1],[.025,.975],axis=0)
    return pd.DataFrame(dict(measure=EFFECT,upper=points[0],lower=points[1],difference=points[0]-points[1],low=lo,high=hi))

def contrasts(obs,idx,weights,model):
    reports=[];sample=[]
    for age,mark in ASSAYS:
        names=[k for gt in ['ctrl','mut'] for k in tracknames(mark,gt,age)]
        # Use the other half of adult H3K27me3 if the match involved its controls.
        if age=='adult' and mark=='me3' and model in ('baseline_A','baseline_B'):
            indices=[2,3,6,7] if model=='baseline_A' else [0,1,4,5]
            names=[names[i] for i in indices]
        cols=[grid.LAB.index(k) for k in names]
        mat={}
        for region,(ok,v) in obs.items():
            valid=ok[idx]
            w=[p*valid/(p@valid) for p in weights]
            m=v[idx][:,cols]
            h=w[0]@m;l=w[1]@m
            ratio=np.log2(h/l)
            assert np.isfinite(ratio).all()
            mat[region]=ratio
            for i,key in enumerate(names):
                sample.append(dict(stage=age,mark=mark,region=region,track=key,upper=h[i],lower=l[i],ratio=ratio[i]))
        for region in ['near','outer']:
            mat['center_minus_'+region]=mat['center']-mat[region]
        for region,ratio in mat.items():
            a=ci(ratio,True)
            b=ci(ratio,False)
            c,m=np.split(ratio,2)
            reports.append(dict(stage=age,mark=mark,region=region,n=len(c),**a,welch_low=b['low'],welch_high=b['high'],
                    minimum=(m-c).min(),maximum=(m-c).max(),cross_min=m.min()-c.max(),cross_max=m.max()-c.min()))
    return pd.DataFrame(reports),pd.DataFrame(sample)

def run():
    data0,m=data()
    # Avoid varying samples among the local and outer contrasts. Require the same central and 3-10 kb support.
    use=m['center'][0]&m['near'][0]&m['outer'][0]
    d=data0[use].copy()
    assert d[TEST+EFFECT].notna().all().all()
    print('Common coverage',len(d),'of',len(data0),flush=True)
    detail=[];library=[];measures=[];support=[];assign=[]
    for score in TEST:
        cut=d.loc[~d.held,score].quantile([.25,.75]).to_numpy()
        for selected,pop in [('all',d),('holdout',d[d.held])]:
            x=pop[(pop[score]<=cut[0])|(pop[score]>=cut[1])].copy()
            target=x[score]>=cut[1]
            methods=['unadjusted','local']
            if score in ['outer_P21mP7','outer_P21mP7_no_shared','outer_P21','outer_P21mP12_IP']:
                methods.extend(['regional','trajectory','full','baseline_A','baseline_B'])
            for mode in methods:
                label=dict(score=score,scope=selected,model=mode)
                cov=design0(x,mode)
                rep=dict(**label,n=len(pop),low_cut=cut[0],high_cut=cut[1],n_high=target.sum(),n_low=(~target).sum())
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter('error',PerfectSeparationWarning)
                        h,l,z=weigh(target,cov)
                except (BalanceFailure,PerfectSeparationWarning) as err:
                    support.append(dict(**rep,supported=False,reason=str(err)))
                    continue
                support.append(dict(**rep,supported=True,ess_high=1/(h@h),ess_low=1/(l@l),max_high=h.max(),max_low=l.max(),
                            max_smd=(z.weighted_smd.abs().max() if len(z) else 0.)))
                r,s=contrasts(m,x.index.to_numpy(),(h,l),mode)
                detail.append(r.assign(**label))
                library.append(s.assign(**label))
                measures.append(effects(x,(h,l)).assign(**label))
                assign.append(pd.DataFrame(dict(**label,landmark=x.landmark,upper=h,lower=l)))
    v=pd.concat(detail,ignore_index=True)
    write(pd.DataFrame(support),TAB/'regional_balance.tsv')
    write(v,TAB/'regional_effects.tsv.gz')
    write(pd.concat(library,ignore_index=True),TAB/'regional_libraries.tsv.gz')
    write(pd.concat(measures,ignore_index=True),TAB/'regional_covariates.tsv.gz')
    write(pd.concat(assign,ignore_index=True),TAB/'regional_weights.tsv.gz')
    show=v.query("mark=='me3' and stage=='adult' and scope=='all' and (model=='local' or score=='outer_P21mP7')")
    print(show.pivot(index=['score','model'],columns='region',values='estimate').round(3).to_string())
    print(show.query("region=='center_minus_outer'")[['score','model','estimate','low','high','minimum','maximum']].round(3).to_string(index=False))
if __name__=='__main__':run()
