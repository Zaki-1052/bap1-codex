# investigations/contacts/code/k36_three.py
"""Quantify the compartment contrasts inside H3K36me2 and H2AK119ub strata."""
from common import *
from k36_context import K0,UK,PC,K3,U0,DNA
from multi25 import metadata,library_model,CG_M
from scipy.stats import spearmanr
import pyarrow as pa
pa.set_cpu_count(1);pa.set_io_thread_count(1)

def main():
    info()
    d=pd.read_parquet(CACHE/'context25.parquet',use_threads=False)
    d.loc[d.full_n.lt(10),'full_total']=np.nan
    markers=[UK,PC,K3,K0,U0,'adult_gst_response','adult_ub_logdiff','adult_k36me2_logmean',
       'adult_meanpc','adult_ctrl','adult_ac_response','adult_me3_response','adult_atac_response',
       'P12_total_response','P12_fraction_response','P13_change','cov_mean','cov_change',
       'adult_total_baseline','adult_fraction_baseline','all_CAC_base','all_CAC_diff','all_CC_diff',
       'all_CTC_diff','all_other_CA_diff','emseq_CAC','wgbs_CAC','wgc_delta_pool','full_total',
       'far_CAC_diff',*DNA]
    corr=d[markers].corr(method='spearman')
    tsv(corr.rename_axis('measure').reset_index(),'k36_correlations.tsv')
    for f,k in [(K0,'k'),(UK,'u'),(PC,'p')]: d[k]=pd.qcut(d[f],5,labels=False)+1
    stats=[]
    summary=d.groupby(['k','u','p'])[markers].mean().join(d.groupby(['k','u','p']).size().rename('bins')).reset_index()
    tsv(summary,'k36_three.tsv')
    for (k,u,p),g in d.groupby(['k','u','p']):
        for y in DNA+['all_CAC_diff','adult_gst_response','full_total','far_CAC_diff']:
            v=g[y].dropna()
            stats.append([k,u,p,y,len(v),v.mean(),v.median(),v.quantile(.25),v.quantile(.75),
                         (v>0).sum(),(v>1).sum(),(v< -1).sum()])
    tsv(pd.DataFrame(stats,columns=['k','u','p','outcome','n','mean','median','q25','q75','n_pos','n_gain_1','n_loss_1']),
           'k36_prevalence.tsv')
    _,_,md=metadata()
    entire=pd.read_parquet(CACHE/'multi25.parquet',use_threads=False).query('clean').reset_index(drop=True)
    raw=entire.loc[entire.ncg.ge(10)].reset_index(drop=True)
    assert raw[['chrom','start']].equals(d[['chrom','start']])
    estimates=[];samples=[]
    for m in CG_M+['gst']:
        frame=md.loc[(md.stage=='adult')&(md.mark==m)]
        value=raw[frame.track]
        if m=='gst': value=entire[frame.track].rank(pct=True).loc[entire.ncg.ge(10)].reset_index(drop=True)
        v=value.groupby([d.k,d.u,d.p]).mean()*100.
        for (k,u,p),ob in v.iterrows():
            coef=library_model(frame,ob.to_numpy())
            expected=summary.query('k==@k and u==@u and p==@p').iloc[0]
            np.testing.assert_allclose(coef[0],expected[f'adult_{m}_response'],atol=1.e-7)
            estimates.append([k,u,p,m,*coef])
            samples.extend([[k,u,p,m,row.track,row.sex,row.condition,row.batch,x] for row,x in zip(frame.itertuples(),ob,strict=True)])
        for k in [1,5]:
            a=v.loc[(k,5,5)].to_numpy()-v.loc[(k,5,1)].to_numpy()
            estimates.append([k,5,'5_minus_1',m,*library_model(frame,a)])
    tsv(pd.DataFrame(estimates,columns=['k','u','p','outcome','mean','se','lo','hi','p_value','df']),'k36_three_library.tsv')
    tsv(pd.DataFrame(samples,columns=['k','u','p','outcome','sample','sex','condition','batch','level']),'k36_three_samples.tsv.gz')
    print(summary.loc[summary.u.eq(5)&summary.k.isin([1,5])&summary.p.isin([1,5])].round(4).to_string(index=False))
    print('rho pooled K and pooled U',corr.loc[K0,U0])
if __name__=='__main__': main()
