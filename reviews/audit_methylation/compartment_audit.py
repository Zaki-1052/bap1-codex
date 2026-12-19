# research/reviews/audit_methylation/compartment_audit.py
"""Reproduce PC1 and methylation summaries and inspect enzyme-path claims."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy import stats
from gst_legacy_overlap import ROOT, TABLES, AUTOSOMES

def slope(x,y):
    x=np.asarray(x);y=np.asarray(y)
    return np.cov(x,y,ddof=0)[0,1]/np.var(x)

def mediation(genes):
    X,M,H=genes[["mean_ctrl_pc1","mc_diff","hmc_diff"]].to_numpy().T
    r_m,r_h,c=np.corrcoef([X,M,H])[[0,0,1],[1,2,2]]
    tet = r_h*(c-r_m*r_h)/(1-r_h**2)/r_m
    dm = r_m*(c-r_m*r_h)/(1-r_m**2)/r_h
    algebraic_ratio = (r_h**2/(1-r_h**2))/(r_m**2/(1-r_m**2))
    observed = pd.read_table(TABLES/'90_mediation_comparison.tsv').proportion_mediated
    assert np.allclose([tet,dm],observed,atol=1e-10)
    assert abs(tet/dm-algebraic_ratio)<1e-11
    return pd.DataFrame([{
        'n':len(genes),'r_pc1_M':r_m,'r_pc1_H':r_h,'r_M_H':c,
        'pc1_beta_M':slope(X,M),'pc1_beta_H':slope(X,H),
        'H_as_mediator_fraction':tet,'M_as_mediator_fraction':dm,
        'ratio_of_reported_mediation_fractions':tet/dm,'ratio_from_pc1_correlations_only':algebraic_ratio
    }])

def loo_interval(df, func):
    auto=df[df.chrom.isin(AUTOSOMES)]
    center=func(auto)
    leave=np.array([func(auto[auto.chrom != c]) for c in AUTOSOMES])
    se=np.sqrt((len(leave)-1)/len(leave) * np.sum((leave-leave.mean())**2))
    width=stats.t.ppf(.975,len(leave)-1)*se
    return center, center-width, center+width

def batch_variables(data):
    data=data.copy()
    for batch in (1,2):
        suf='' if batch==1 else '-B2'
        for k in ['mc','hmc']:
            ctrl=[f'evoC-Bap1-ctrl-{sex}{suf}_{k}' for sex in ['M','F']]
            mut=[f'evoC-Bap1-mut-{sex}{suf}_{k}' for sex in ['M','F']]
            data[f'ctrl_{k}_b{batch}']=data[ctrl].mean(axis=1,skipna=False)
            data[f'mut_{k}_b{batch}']=data[mut].mean(axis=1,skipna=False)
            data[f'delta_{k}_b{batch}']=data[f'mut_{k}_b{batch}']-data[f'ctrl_{k}_b{batch}']
        data[f'ctrl_share_b{batch}']=data[f'ctrl_hmc_b{batch}']/(data[f'ctrl_mc_b{batch}']+data[f'ctrl_hmc_b{batch}'])
        data[f'mut_share_b{batch}']=data[f'mut_hmc_b{batch}']/(data[f'mut_mc_b{batch}']+data[f'mut_hmc_b{batch}'])
        data[f'delta_share_b{batch}']=data[f'mut_share_b{batch}']-data[f'ctrl_share_b{batch}']
    return data

def baseline_checks(shift,source):
    # Match to data with the legacy methylation values and preserved coordinates.
    # The §91 export has discarded actual gene-body coordinates. Restrict to
    # uniquely named records in the original count release.
    one=source[~source.name.duplicated(keep=False)]
    data=shift.merge(one,left_on='gene_name',right_on='name',validate='one_to_one')
    err=(data.hmc_diff-data.hmc_delta).abs().max()
    assert err<1e-10,err
    b=batch_variables(data)
    labels=[]
    for batch in [1,2]:
        for outcome in [1,2]:
            x=f'ctrl_hmc_b{batch}';y=f'delta_hmc_b{outcome}'
            q=b.dropna(subset=[x,y]).copy()
            spearman=lambda z:stats.spearmanr(z[x],z[y]).statistic
            labels.append({'predictor':x,'outcome':y,'n':len(q),
                           'rho':spearman(q),'autosome_rho':loo_interval(q,spearman)[0],
                           'chr_omit_low':loo_interval(q,spearman)[1],'chr_omit_high':loo_interval(q,spearman)[2]})
    q=b.dropna(subset=['hmc_ctrl_level','hmc_diff'])
    spearman=lambda z:stats.spearmanr(z.hmc_ctrl_level,z.hmc_diff).statistic
    labels.append({'predictor':'legacy_ctrl_mean','outcome':'legacy_mut_minus_ctrl','n':len(q),'rho':spearman(q),
                   'autosome_rho':loo_interval(q,spearman)[0],
                   'chr_omit_low':loo_interval(q,spearman)[1],'chr_omit_high':loo_interval(q,spearman)[2]})
    return pd.DataFrame(labels)

def slopes_by_group(source):
    diff=pd.read_table(TABLES/'diffbind_gene_level_all_marks.tsv')
    neuronal=set(pd.read_table(TABLES/'72_neuronal_gene_set_go_derived.tsv').gene)
    # For original reproduction use the section-78 universe with exact gene
    # intervals from the mC record and its published paired-hmC value.
    diff['chrom']=diff.chr
    diff['is_neuronal']=diff.gene.isin(neuronal)
    rows=[]
    for label,data in [('all',diff),('neuronal',diff[diff.is_neuronal]),('non_neuronal',diff[~diff.is_neuronal])]:
        x,y=data.hmc_diff,data.mc_diff
        b=slope(x,y)
        intercept=y.mean()-b*x.mean()
        ci=loo_interval(data,lambda z:slope(z.hmc_diff,z.mc_diff))
        rows.append({'comparison':'legacy','group':label,'n':len(data),'slope':b,'intercept':intercept,
                     'mean_total':(x+y).mean(),'abs_total_gt1pp':((x+y).abs()>.01).sum(),
                     'slope_autosome':ci[0],'chr_omit_low':ci[1],'chr_omit_high':ci[2]})
    comparison=lambda z:slope(z.loc[z.is_neuronal,'hmc_diff'],z.loc[z.is_neuronal,'mc_diff'])-slope(z.loc[~z.is_neuronal,'hmc_diff'],z.loc[~z.is_neuronal,'mc_diff'])
    delta=loo_interval(diff,comparison)
    rows.append({'comparison':'legacy','group':'neuronal_minus_nonneuronal_slope','n':len(diff),
                 'slope':comparison(diff),'slope_autosome':delta[0],'chr_omit_low':delta[1],'chr_omit_high':delta[2]})
    # The two collection batches give independent sampling errors. Use an IV-
    # style ratio of cross-batch covariances as a sensitivity for shared-call
    # sampling errors, not a definitive biological slope.
    d=batch_variables(source[source.analysis].copy())
    d['is_neuronal']=d.name.isin(neuronal)
    cols=[f'delta_{mod}_b{k}' for mod in ['mc','hmc'] for k in [1,2]]
    d=d.dropna(subset=cols)
    def cross_slope(z):
        H1,H2,M1,M2=z[['delta_hmc_b1','delta_hmc_b2','delta_mc_b1','delta_mc_b2']].to_numpy().T
        return (np.cov(H1,M2,ddof=0)[0,1]+np.cov(H2,M1,ddof=0)[0,1])/(2*np.cov(H1,H2,ddof=0)[0,1])
    for label,data in [('all',d),('neuronal',d[d.is_neuronal]),('non_neuronal',d[~d.is_neuronal])]:
        h=(data.delta_hmc_b1+data.delta_hmc_b2)/2; m=(data.delta_mc_b1+data.delta_mc_b2)/2
        rows.append({'comparison':'matched_intervals','group':label,'n':len(data),
                     'slope':slope(h,m),'mean_total':(h+m).mean(),'abs_total_gt1pp':((h+m).abs()>.01).sum()})
        ci=loo_interval(data,cross_slope)
        rows.append({'comparison':'cross_batch_covariance','group':label,'n':len(data),'slope':cross_slope(data),
                     'slope_autosome':ci[0],'chr_omit_low':ci[1],'chr_omit_high':ci[2]})
    comparison=lambda z:cross_slope(z[z.is_neuronal])-cross_slope(z[~z.is_neuronal])
    ci=loo_interval(d,comparison)
    rows.append({'comparison':'cross_batch_covariance','group':'neuronal_minus_nonneuronal_slope','n':len(d),
                 'slope':comparison(d),'slope_autosome':ci[0],'chr_omit_low':ci[1],'chr_omit_high':ci[2]})
    return pd.DataFrame(rows)

def global_summary():
    d=pd.read_table(TABLES/'64_global_methylation_summary.tsv')
    d['untyped_pct']=d.modC_pct-d['5mC_pct']-d['5hmC_pct']
    key=['sex','batch'];cols=['5mC_pct','5hmC_pct','modC_pct','untyped_pct','unmethylated_pct']
    p=d.groupby(['condition',*key])[cols].mean().unstack('condition')
    assert len(p)==4
    rows=pd.DataFrame({col:p[(col,'Mutant')]-p[(col,'Control')] for col in cols})
    rows['legacy_plot_label']=['F-B1','M-B1','F-B2','M-B2']
    rows['correct_label']=[('F' if sex=='Female' else 'M')+f'-B{batch}' for sex,batch in rows.index]
    return rows.reset_index()

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    source=pd.read_table(ROOT/'research/investigations/spatial/legacy/adult_genes.tsv.gz')
    d=pd.read_table(TABLES/'90_per_gene_pc1_assignment.tsv')
    s=pd.read_table(TABLES/'91_per_gene_shift_stoichiometry.tsv')
    med=mediation(d);med.to_csv(args.output/'mediation_algebra.tsv',sep='\t',index=False)
    print(med.to_string(index=False))
    baseline=baseline_checks(s,source);baseline.to_csv(args.output/'baseline_coupling.tsv',sep='\t',index=False)
    print(baseline.to_string(index=False))
    slopes=slopes_by_group(source);slopes.to_csv(args.output/'stoichiometric_slopes_revision.tsv',sep='\t',index=False)
    print(slopes.to_string(index=False))
    glob=global_summary();glob.to_csv(args.output/'global_pair_label_correction.tsv',sep='\t',index=False)
    print(glob.to_string(index=False))

if __name__=='__main__':
    main()
