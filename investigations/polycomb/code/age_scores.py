# investigations/polycomb/code/age_scores.py
"""Freeze high/low H3K36me2 comparison weights without conditioning on the H3K27me3 outcome."""
from k36_six import *
from models import inputs as predictor_data

def broader():
    d=read_panel(use='all')
    d=d[d.epi_ac&d.direction.eq('gain')].reset_index(drop=True)
    assert len(d)==5037
    near=read_panel(use='all',window='near').set_index('landmark').loc[d.landmark].reset_index()
    for k in ('ub_c','ub_d','ac_c','ac_d'):
        d['n_'+k]=near[k]
    d['gc']=near.gc
    d['lnref']=np.log1p(near.nref)
    d['lntss']=np.log1p(d.tss_dist)
    d['lnwidth']=np.log1p(d.width)
    d['depth']=d.ncg/d.nref.clip(lower=1)
    return d

def setup(d,assay):
    x=d.copy()
    for j,letter in enumerate(('A','B')):
        suffix='a' if j==0 else 'b'
        x[letter+'_ctrl']=d['e_me3_'+suffix+'_c']
        x[letter+'_diff']=d['e_me3_'+suffix+'_d']
    if 'rna_cov_change' in x:
        r=read(RNA)
        keys=pd.MultiIndex.from_arrays([x.chrom,x.center//25000*25000])
        y=r.set_index(['chrom','start']).reindex(keys)
        a=y[RNA_LIB].to_numpy().reshape(len(x),2,7)
        x['rna_baseline']=a[:,0,[0,1,3]].mean(axis=1)
        x['rna_held']=(a[:,1,[2,4,5,6]]-a[:,0,[2,4,5,6]]).mean(axis=1)
    return x

def design_for(x,rule):
    # P12 control H3K27me3 measurements are deliberately removed from the age-interaction match.
    a=design_forecast(x,'loc','k36me2_d')
    a=a[[k for k in a if 'e_me3' not in k]].copy()
    assert not any('me3' in k for k in a.columns)
    for col in ('k36_baseline','tri_baseline'):
        a[col]=x[col]
        a[col+'_sq']=x[col]**2
    if rule in ['early_marks','RNA','balance_A','balance_B','balance_all']:
        for col in ('e_ub_c','e_ub_d','e_ac_c','e_ac_d'):
            a[col]=x[col]
    if rule in ['RNA','balance_A','balance_B','balance_all']:
        for col in ('rna_baseline','pc_c','z_c','f_ac_c','f_ub_c'):
            a[col]=x[col]
    if rule.startswith('balance_'):
        stage=rule.split('_')[1]
        for tag in (['A','B'] if stage=='all' else [stage]):
            for col in (tag+'_ctrl',tag+'_diff'):
                a[col]=x[col]
                a[col+'_sq']=x[col]**2
    assert np.isfinite(a.to_numpy()).all()
    return a

def fit_weights(d,rule,label):
    vals=assay_panels(d)
    x=setup(d,vals)
    m=vals['k36me2'];v=vals['k36me3']
    rows=[];mix=[];missing=[]
    for num,(s,b,t) in enumerate(pairs('balanced')):
        assert len(set(s.tolist()+b.tolist()+t.tolist()))==6
        score=(m[:,1,s]-m[:,0,s]).mean(axis=1)
        x['k36_baseline']=m[:,0,b].mean(axis=1)
        x['tri_baseline']=v[:,0,b].mean(axis=1)
        q=np.quantile(score,[.25,.75])
        keep=(score>=q[1])|(score<=q[0])
        pick=score[keep]>=q[1]
        y=x[keep].reset_index(drop=True)
        design=design_for(y,rule)
        key=dict(population=label,rule=rule,split=num,assignment=','.join(map(str,s+1)),
                 baseline=','.join(map(str,b+1)),validation=','.join(map(str,t+1)))
        try:
            with warnings.catch_warnings():
                warnings.simplefilter('error',PerfectSeparationWarning)
                hi,lo,bal=weigh(pick,design)
        except (BalanceFailure,PerfectSeparationWarning) as e:
            missing.append({**key,'reason':str(e)})
            continue
        w=np.zeros((len(x),2))
        w[keep]=np.column_stack([hi,lo]);mix.append(w)
        j=w[:,0]-w[:,1]
        rows.append({**key,'upper':int(pick.sum()),'lower':int((~pick).sum()),'cut_lo':q[0],'cut_hi':q[1],
                  'ess_upper':1/(hi@hi),'ess_lower':1/(lo@lo),'max_smd':bal.weighted_smd.abs().max(),
                  'picked_k36':j@score,'validation_k36':j@((m[:,1,t]-m[:,0,t]).mean(axis=1)),
                  'validation_tri':j@((v[:,1,t]-v[:,0,t]).mean(axis=1)),
                  'adult_ub':j@x.ub_d,'adult_ac':j@x.ac_d,'early_ub':j@x.e_ub_d,'early_ac':j@x.e_ac_d,
                  'early_A':j@x.A_diff,'early_B':j@x.B_diff,'adult_K27':j@x.me3_d,
                  'early_K27':j@x.e_me3_d,'rna_held':j@x.rna_held})
    if not mix:raise RuntimeError((label,rule,'all splits unsupported'))
    w=np.mean(mix,axis=0)
    assert min(w.min(axis=0))>=0
    np.testing.assert_allclose(w.sum(axis=0),np.ones(2))
    # A site can be upper under one held-out sample split and lower under another.
    report=pd.DataFrame(dict(population=label,rule=rule,landmark=x.landmark,upper=w[:,0],lower=w[:,1]))
    return report,rows,missing

def main():
    full=broader()
    d=classify(calibrated(test_frame('all'),'all')[0],'holdout').copy()
    assert len(d)==4752
    most=d.assign(bin=d.center//25000).sort_values(['ac_c','center'],ascending=[False,True]).drop_duplicates(['chrom','bin'])
    panels={'primary':d,'broad':full,'no_new':d[~d.relative_new],'not_top':d[d.me3_d<d.me3_d.quantile(.95)],
            'one_per_bin':most,'holdout':d[d.held],'distal':d[d.tss_dist.gt(2000)&~d.cgi]}
    profiles=[];parts=[];failed=[]
    for name,x in panels.items():
        rules=['base']
        if name=='primary':rules+=['early_marks','RNA','balance_A','balance_B','balance_all']
        for rule in rules:
            w,rows,miss=fit_weights(x.reset_index(drop=True),rule,name)
            profiles.append(w)
            parts.extend(rows); failed.extend(miss)
            print(name,rule,len(x),len(rows),'supported splits',len(miss),'unsupported',flush=True)
    rep=pd.DataFrame(parts)
    df=pd.concat(profiles,ignore_index=True)
    assert not df.duplicated(['population','rule','landmark']).any()
    mids=rep.groupby(['population','rule']).mean(numeric_only=True).reset_index()
    print(mids[['population','rule','ess_upper','ess_lower','validation_k36','early_K27','adult_K27','early_ub','early_ac','rna_held']].round(3).to_string(index=False))
    write(df,TAB/'timing_weights.tsv.gz')
    write(rep,TAB/'timing_split.tsv.gz')
    write(mids,TAB/'timing_support.tsv')
    write(pd.DataFrame(failed,columns=['population','rule','split','assignment','baseline','validation','reason']),TAB/'timing_unsupported.tsv')

if __name__=='__main__':main()
