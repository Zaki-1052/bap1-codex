# investigations/polycomb/code/legacy.py
"""Recover adult biomodal sections 39–41 and locate the paired H3K36 observations."""
from helpers import *
import statsmodels.api as sm
from scipy.stats import mannwhitneyu
import shutil

OLD=D/'plots/visualizations/tables'
SCRIPTS=D/'scripts/viz_sections'
SRC={
    'profile':OLD/'h3k36_combined_gene_profile.tsv','correlations':OLD/'h3k36_expanded_correlations.tsv',
    'logistic':OLD/'extended_logistic_regression_6mark.tsv','me2gene':OLD/'h3k36me2_gene_level_summary.tsv',
    'me3gene':OLD/'h3k36me3_gene_level_summary.tsv','multi':OLD/'diffbind_gene_level_all_marks.tsv',
    'boundary':OLD/'h3k36me2_k27me3_boundary_analysis.tsv','attribution':OLD/'dnmt3a_vs_dnmt3b_pathway_attribution.tsv',
    'me2':D/'peaks/03_2026_H3K36me2 files/260221_H3K36me2_macs2_narrow_diffbind_withsummits_results copy.txt',
    'me3':D/'peaks/03_2026_H3K36me3 files/260221_seacr_stringent_summits_diffbind_results.txt',
    'test_me2':DPA/'H3K36me2/260221_H3K36me2_summits/260221_H3K36me2_summits_diffbind_results.txt',
    'me3_reference':M/'peaks/beds/H3K27me3CerebellumLate1.bed',
    'old_doc':D/'docs/results/section_38_41_h3k36_dnmt_discrimination.md',
    'old_note':D/'peaks/k36me2-3-results.md','config':SCRIPTS/'_shared_config.R',
    **{f'section{k}':one(SCRIPTS,f'section_{k}_*.R') for k in [38,39,40,41]},
}
MARKS_OLD=['mc_diff','hmc_diff','delta_ratio','me3_fold','me2_fold','k119ub_fold','k27me3_fold','k27ac_fold','atac_fold']
FOLDS=['atac_fold','k27ac_fold','k27me3_fold','k119ub_fold','me2_fold','me3_fold']
def recover():
    refs=HERE/'earlier'
    refs.mkdir(exist_ok=True)
    write(pd.DataFrame([dict(key=k,path=f,sha256=hash_file(f),bytes=f.stat().st_size) for k,f in SRC.items()]),TAB/'old_paths.tsv')
    assert hash_file(SRC['test_me2'])==hash_file(SRC['me2'])
    for p in ['correlations','logistic','boundary']:
        shutil.copyfile(SRC[p],refs/SRC[p].name)
    a=read(SRC['profile'])
    old=read(SRC['correlations'])
    labels=old.variable.to_list()
    assert len(a)==20915 and a.gene.is_unique
    rs=a[MARKS_OLD].corr(method='spearman',min_periods=10)
    np.testing.assert_allclose(rs.to_numpy(),old[labels].to_numpy(),atol=1e-8,rtol=1e-8)
    ns=a[MARKS_OLD].notna().astype(int)
    denom=ns.T@ns
    write(denom.reset_index(),TAB/'old_corr_n.tsv')
    print('recover matrix max error',abs(rs.to_numpy()-old[labels].to_numpy()).max())
    print(denom.to_string())
    x=a.dropna(subset=FOLDS+['mc_diff','mc_sig']).copy()
    hyper=x.mc_sig & (x.mc_diff>0)
    fit=sm.GLM(hyper.astype(float),sm.add_constant(x[FOLDS]),family=sm.families.Binomial()).fit(tol=1e-12)
    check=read(SRC['logistic']).set_index('term').loc[FOLDS]
    c=fit.params.loc[FOLDS]
    print('complete',len(x),'hyper',int(hyper.sum()),'max deviation',abs(c-check.estimate).max())
    np.testing.assert_allclose(c,check.estimate,atol=1e-5)
    report=pd.DataFrame(dict(term=FOLDS,n=len(x),hyper=hyper.sum(),estimate=c.to_numpy(),or_recalc=np.exp(c).to_numpy(),
        archived_or=check['or'].to_numpy(),lower=np.exp(fit.conf_int().loc[FOLDS,0]).to_numpy(),
        upper=np.exp(fit.conf_int().loc[FOLDS,1]).to_numpy()))
    write(report,TAB/'old_recovered_model.tsv')
    # Reconstruct the original deterministic labels. They are descriptive overlap labels.
    g=read(SRC['multi'])[['gene','chr','start','end','k119ub_fdr']]
    assert g.gene.is_unique
    a=a.merge(g,on='gene',how='left',validate='one_to_one')
    assert a.chr.notna().all()
    z=a[a.mc_sig & (a.mc_diff>0)].copy()
    for mark in ['k119ub','me2','me3']:
        z[mark+'_up']=(z[mark+'_fdr']<.05)&(z[mark+'_fold']>0)
        z[mark+'_observed']=z[mark+'_fold'].notna()
    print('hyper',len(z),z[['me2_up','me3_up','k119ub_up','me2_observed','me3_observed','k119ub_observed']].sum())
    z['order_me3first']=np.select([z.k119ub_up&z.me3_up,z.k119ub_up&z.me2_up,z.k119ub_up,z.me3_up,z.me2_up],
             ['K119ub+me3','K119ub+me2','K119ub','me3','me2'],default='none')
    z['order_me2first']=np.select([z.k119ub_up&z.me2_up,z.k119ub_up&z.me3_up,z.k119ub_up,z.me2_up,z.me3_up],
             ['K119ub+me2','K119ub+me3','K119ub','me2','me3'],default='none')
    freq=z.groupby(['order_me3first','order_me2first','k119ub_up','me2_up','me3_up','me2_observed','me3_observed','k119ub_observed']).size().reset_index(name='n')
    write(freq,TAB/'old_hyper_overlaps.tsv')
    print(z.order_me3first.value_counts())
    return a

def main():
    old=recover()
    me2=read(SRC['me2'])
    me3=read(SRC['me3'])
    for p in [me2,me3]:
        assert (p.end-p.start+1==p.width).all() and (p.width>0).all()
        print('sizes',p.width.describe().to_dict(),int((p.width!=401).sum()),'sizes different from 401')
        print('raw peak n',len(p),'sig',int((p.FDR<.05).sum()),'direction mismatches',
              int(((p.FDR<.05)&((p.Conc_mut-p.Conc_ctrl)*p.Fold<=0)).sum()))
    # section_39 uses GRanges(start=original BED first, end=last). Before operating in Python
    # convert each 1-based closed interval to 0-based half-open, including the historical 1 bp offset.
    ref=bed(SRC['me3_reference'])
    x=me2.rename(columns={'seqnames':'chrom'}).copy()
    x['start']-=1
    bd=pd.concat([ref.assign(start=ref.start-5001,end=ref.start-1),ref.assign(start=ref.end,end=ref.end+5000)])
    x['edge']=overlap_mask(x,bd)
    x['inside']=overlap_mask(x,ref.assign(start=ref.start-1))
    out=[]
    for nm,v in [('sig',x[x.FDR<.05]),('all',x),('without_peak_overlap',x[~x.inside])]:
        pval=mannwhitneyu(v.loc[v.edge,'Fold'],v.loc[~v.edge,'Fold'],alternative='two-sided',method='asymptotic').pvalue
        for flag,w in v.groupby('edge'):
            out.append(dict(which=nm,edge=flag,n=len(w),positive=int((w.Fold>0).sum()),negative=int((w.Fold<0).sum()),
                        median=w.Fold.median(),mean=w.Fold.mean(),p25=w.Fold.quantile(.25),p75=w.Fold.quantile(.75),
                        overlap_peak=int(w.inside.sum()),legacy_mann_whitney=pval))
    z=pd.DataFrame(out)
    o=read(SRC['boundary'])
    print(z.to_string(index=False))
    r=z[z.which=='sig'].sort_values('edge',ascending=False)
    np.testing.assert_array_equal(r.n.to_numpy(),o.n_peaks.to_numpy())
    np.testing.assert_allclose(r['median'].to_numpy(),o.median_fold.to_numpy(),atol=1e-8)
    np.testing.assert_allclose(r.legacy_mann_whitney.to_numpy(),o.wilcoxon_p.to_numpy(),atol=0,rtol=1e-3)
    write(z,TAB/'old_boundary.tsv')
    # Recover which two old summit windows the correlations actually compared.
    # Exact uniqueness of the saved ordered pair at 9 significant decimal digits is required.
    records=[]
    for label,peaks in [('me2',me2[me2.FDR<.05]),('me3',me3)]:
        def fingerprint(z,fdr):
            return pd.Series([f'{f:.9g}|{p:.9g}' for f,p in zip(z,fdr)],index=z.index)
        key=label+'_key'
        old[key]=fingerprint(old[label+'_fold'],old[label+'_fdr'])
        y=peaks[['seqnames','start','end','Fold','FDR']].copy()
        y[key]=fingerprint(peaks.Fold,peaks.FDR)
        y=y[~y[key].duplicated(keep=False)].copy()
        y=y.rename(columns={k:label+'_'+k for k in y if k!=key})
        n0=len(old)
        old=old.merge(y,on=key,how='left',validate='many_to_one')
        assert len(old)==n0
        hit=old[label+'_Fold'].notna()
        print(label,'matched',int(hit.sum()),'of',int(old[label+'_fold'].notna().sum()))
        np.testing.assert_allclose(old.loc[hit,label+'_Fold'],old.loc[hit,label+'_fold'],rtol=1e-9,atol=1e-12)
        np.testing.assert_allclose(old.loc[hit,label+'_FDR'],old.loc[hit,label+'_fdr'],rtol=1e-9,atol=1e-12)
        old[label+'_inside']=hit&(old[label+'_seqnames']==old.chr)&(old[label+'_end']>old.start)&(old[label+'_start']-1<=old.end)
    both=old.dropna(subset=['me2_Fold','me3_Fold']).copy()
    same=both.me2_seqnames==both.me3_seqnames
    both['midpoint_separation']=np.where(same,abs(both.me2_start+both.me2_end-both.me3_start-both.me3_end)/2,np.nan)
    both['same_interval_overlap']=same & (both.me2_start<=both.me3_end) & (both.me3_start<=both.me2_end)
    print('pairs',len(both),'same chrom',int(same.sum()),'overlap',int(both.same_interval_overlap.sum()))
    print(both.midpoint_separation.quantile([.1,.25,.5,.75,.9,.99]).to_dict())
    print('both in assigned body',int((both.me2_inside&both.me3_inside).sum()))
    write(both[['gene','chr','start','end','me2_seqnames','me2_start','me2_end','me2_Fold','me2_FDR','me2_inside',
               'me3_seqnames','me3_start','me3_end','me3_Fold','me3_FDR','me3_inside','midpoint_separation','same_interval_overlap']],
               TAB/'old_pairs.tsv.gz')
    write(old.drop(columns=['me2_key','me3_key']),TAB/'old_profile.tsv.gz')
if __name__=='__main__':
    main()
