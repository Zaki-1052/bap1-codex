# investigations/polycomb/code/count_validation.py
"""Check H3K36 associations using different signal scales and archived peak-count observations."""
from k36split import *
from gene_units import add_stats,genes,ranks

def assay_counts(d):
    x=pd.read_parquet(RET/'count_positions.parquet',use_threads=False).set_index('landmark').loc[d.landmark].reset_index()
    assert (x.chrom==d.chrom).all()
    if d.assay.eq('ub').all():assert np.array_equal(x.start,d.center-2000)
    if d.assay.eq('genes').all():assert np.array_equal(x.start,d.start)
    return x.drop(columns=['landmark','chrom','start','end'])

def check_gene_scale(use):
    g=genes(use)
    d=pd.concat([g,assay_counts(g)],axis=1)
    out=[]
    u2='k36me2_nos8_ratio';u2a='k36me2full_nos8_ratio';u3='k36me3_six_ratio'
    primary=[u2,u2a,u3,'k36me2_d','k36me3_d','k36me2_rank','k36me3_rank','k36me2_ratio','k36me3_ratio']
    cols=['me3_d','ub_d','RNA','workbook_RNA','mc_d','hmc_d','sum_d']
    pairs=[(a,b) for a in primary for b in cols]+[(u2,u3),(u2a,u3),(u2,'k36me2_d'),(u3,'k36me3_d'),
        ('k36me2_d','k36me3_d'),('k36me2_ratio','k36me3_ratio'),('k36me2_rank','k36me3_rank')]
    eligible=d.in_evoC&d.ncg.ge(10)
    active=d.expression.ge(100)
    countable=d.k36me2_n.gt(0)&d.k36me3_n.gt(0)
    old=d.same&d.me2_fold.notna()&d.me3_fold.notna()
    for k,m in {'all':eligible,'active':eligible&active,'old_both':old,'old_both_active':old&active,'both_counted':eligible&countable,
             'active_counted':eligible&active&countable,'isolated_active_counted':eligible&active&countable&~d.overlapping_gene}.items():
        out+=ranks(d[m],k,pairs,jk=k in ['active_counted','old_both'])
    out=pd.DataFrame(out)
    write(out,TAB/f'k36scale_genes_{use}.tsv')
    print(out[(out.subset=='active_counted')&out.y.isin(['RNA','mc_d','k36me3_d',u3,'k36me3_rank'])].round(3).to_string(index=False))
    write(d[['name','chrom','ensembl','bp','expression','k36me2_n','k36me3_n',u2,u2a,u3,'k36me2_d','k36me3_d']],
          TAB/f'k36scale_genes_{use}_data.tsv.gz',float_format='%.7g')

def training_scale(use):
    d=test_frame(use)
    p=fetch('ub','local').set_index('row').loc[d.row].reset_index(drop=True)
    # Rank scales estimated across the full control-active set, without selecting on the H3K36 change.
    a=add_stats(p)
    x=pd.concat([d,a[[k for k in a if k not in d]],assay_counts(d)],axis=1)
    rna=rnamatrix(d)
    x['rna_start']=rna[:,0,[0,1,3]].mean(axis=1)
    x['rna_held']=(rna[:,1,[2,4,5,6]]-rna[:,0,[2,4,5,6]]).mean(axis=1)
    cols,mat=source_matrix(d)
    readout=[];bal=[];summ=[];failed=[]
    for mark in ('k36me2','k36me3'):
        x['other_baseline']=x['k36me2_c' if mark=='k36me3' else 'k36me3_c']
        sources=[f'{mark}_{k}' for k in ('d','ratio','rank','six_ratio','six_log')]
        if mark=='k36me2':sources+=['k36me2_all_d','k36me2_nos8_ratio','k36me2_nos8_log','k36me2full_nos8_ratio']
        for score in sources:
            raw=x[score]
            floor,ceil=raw.quantile([.25,.75])
            target=(raw>=ceil);keep=(raw<=floor)|target
            q=x[keep].reset_index(drop=True)
            assign=target[keep].to_numpy()
            for mode in ['loc','expression']:
                extra=['rna_start','other_baseline','pc_c','z_c','k27me1_c','e_ub_c','e_ac_c','f_ub_c','f_ac_c'] if mode=='expression' else []
                xx=design_forecast(q,'loc','k36me2_d')
                for nm in extra:xx[nm]=q[nm].astype(float)
                for nm in ('rna_start','z_c'):
                    if nm in xx:xx[nm+'_sq']=xx[nm]**2
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter("error",PerfectSeparationWarning)
                        hi,lo=weigh(assign,xx)[:2]
                except (PerfectSeparationWarning,BalanceFailure) as exc:
                    failed.append(dict(mark=mark,score=score,mode=mode,reason=str(exc)))
                    continue
                qstats=q[["Fold","ac_d","ub_d","pc_d","me3_c","me3_d","f_me3_d","rna_held","rna_cov_change",
                           "k36me2_d","k36me3_d","sum_c","hmc_d","sum_d","z_d","zac_d"]]
                info=dict(mark=mark,score=score,mode=mode,n=int(raw.notna().sum()),lower=n_lo(lo),upper=n_lo(hi),
                          ess_upper=1/(hi@hi),ess_lower=1/(lo@lo),rho=st.spearmanr(raw.dropna(),x.loc[raw.notna(),mark+'_d']).statistic)
                stats,rows=outcome_stats(cols,mat,np.flatnonzero(keep),hi,lo)
                readout.extend([{**info,**k} for k in stats])
                for nm in qstats:
                    y=qstats[nm].to_numpy()
                    assert np.isfinite(y).all()
                    summ.append({**info,'feature':nm,'high':hi@y,'low':lo@y,'difference':(hi-lo)@y})
    r=pd.DataFrame(readout);u=pd.DataFrame(summ)
    z=u.pivot(index=['score','mode'],columns='feature',values='difference').reset_index()
    tab=r[r.window=='local'].merge(z,on=['score','mode'])
    print(tab[['score','mode','n','rho','ess_upper','ess_lower','ratioD','ratio_low','ratio_high','me3_d','rna_held','sum_d']].round(3).to_string(index=False))
    write(tab,TAB/f'k36scale_{use}.tsv')
    write(r,TAB/f'k36scale_{use}_windows.tsv')
    write(u,TAB/f'k36scale_{use}_means.tsv')
    write(pd.DataFrame(failed,columns=['mark','score','mode','reason']),TAB/f'k36scale_{use}_unsupported.tsv')
def n_lo(w):return int((w>0).sum())
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('use',choices=['training','holdout','all'])
    use=ap.parse_args().use
    check_gene_scale(use)
    training_scale(use)
