# investigations/tet_reference/code/legacy.py
"""Audit source estimates, then perturb one denominator choice at a time."""
from grid import *
from scipy.stats import spearmanr
TAB=D/'plots/visualizations/tables'
a=read(TAB/'tet_ko_comparison_matched_genes.tsv')
z=read(D/'data/tet_ko_gene_signal.tsv')
x=a.merge(z,suffixes=('_b','_t'),on='gene',validate='one_to_one')
assert len(x)==len(a)
assert np.array_equal(x.delta_ratio_tet_b,x.delta_ratio_tet_t)
g=read(O/'legacy_remade.tsv.gz').merge(a,on='gene',validate='one_to_one',suffixes=('_t','_b'))
for key in ['mc_wt','mc_ko','hmc_ko','hmc_wt','ratio_ko','ratio_wt']:
    err=(g[key]-g['re_'+key]).abs()
    print('Autosomal remade',key,len(err),err.max())
    assert err.max()<5.001e-7
print('Coordinate differences',x.chr_b.eq(x.chr_t).value_counts(),(x.start_b-x.start_t).value_counts().head(),(x.end_b-x.end_t).value_counts().head())
print('Baseline floor inspection for matched genes')
rows=[]
def record(d,scope,spec,wt,ko):
    valid=(wt.notna()&ko.notna())
    delta=(ko-wt)[valid]
    delta=delta.mask(delta.abs()<1e-12,0)
    b=d.delta_ratio_bap1[valid]
    rel=delta/wt[valid].clip(lower=.01)
    rows.append(dict(scope=scope,spec=spec,total=len(d),measured=len(delta),pos=(delta>0).sum(),neg=(delta<0).sum(),wt_zero=wt[valid].eq(0).sum(),tk_zero=ko[valid].eq(0).sum(),rel_equal_neg1=(rel==-1).sum(),med_diff=delta.median(),med_rel=rel.median(),rho_abs=spearmanr(b,delta).statistic,rho_rel=spearmanr(d.relative_delta_bap1[valid],rel).statistic))

for name,d,prefix in [('original',x,''),('autosomes_exact',g,'re_')]:
    wt=d[prefix+'ratio_wt']
    tk=d[prefix+'ratio_ko']
    h=d[prefix+'hmc_ko']
    m=d[prefix+'mc_ko']
    hw=d[prefix+'hmc_wt']
    mw=d[prefix+'mc_wt']
    label=d.relative_delta_tet.eq(-1)
    print(name,len(d),'stored -1',label.sum(),'TK h positive',((h>0)&label).sum(),'TK h positive and total<.01',((h>0)&label&(h+m<.01)).sum(),'WT zero positive h',((wt==0)&(hw>0)).sum())
    if name=='original':
        print('summary exact equality relative loss',d.loc[label,'delta_ratio_tet_b'].median(),d.delta_ratio_tet_b.median(),spearmanr(d.delta_ratio_tet_b,d.delta_ratio_bap1).statistic)
    record(d,name,'ratio_columns',wt,tk)
    record(d,name,'without_floor',hw/(hw+mw),h/(h+m))
    if name=='autosomes_exact':
        width=d.end_t-d.start_t+1
        record(d,name,'per_called_cytosine_floor', (hw/(hw+mw)).mask((hw+mw)*width/d.n_wt<.01,0), (h/(h+m)).mask((h+m)*width/d.n_ko<.01,0))
        # Same WT ratio, reduced record density, no change in underlying modification.
        rec_density=(hw+mw)*d.n_ko/d.n_wt
        record(d,name,'WT_scaled_to_TKO_density',wt,(hw/(hw+mw)).where(rec_density>=.01,0))
        for cutoff in [.001,.002,.005,.01]:
            record(d,name,'bp_floor_'+str(cutoff),(hw/(hw+mw)).mask(hw+mw<cutoff,0),(h/(h+m)).mask(h+m<cutoff,0))
out=pd.DataFrame(rows)
print(out.to_string(index=False))
write(out,O/'floor.tsv')
q=read(O/'grid.tsv')
means=[]
for age,d in q.groupby('age'):
    s=d.sum(numeric_only=True)
    means.append(dict(age=age,records=s.records,off_ref=s.n_off,dyads=s.records-s.n_both,both=s.n_both,common_strands=s.n_strands_common,common_dyads=s.n_dyads_common,both_common=s.n_dyads_both,m=np.average(d.mean_m,weights=d.records),h=np.average(d.mean_h,weights=d.records),h_one=s.n_h_one/s.records,at_vertex=s.n_vertices/s.records))
out=pd.DataFrame(means)
write(out,O/'coverage.tsv')
print(out.to_string(index=False))
