# reviews/tet_legacy/denominator.py
"""Independent arithmetic audit of the historical TET comparison and sign truncation."""
from common import *
HERE=Path(__file__).resolve().parent
bpath=D/'plots/visualizations/tables/demethylation_ratio_all_genes.tsv'
tpath=D/'data/tet_ko_gene_signal.tsv'
for p in [bpath,tpath,D/'scripts/preprocess_tet_ko_bigwig.R',D/'scripts/viz_sections/section_26_tet_ko_comparison.R']:
    print(p,hash_file(p))
b=read(bpath)
t=read(tpath)
q=b[['gene','delta_ratio']].merge(t,on='gene',how='inner')
q=q[np.isfinite(q.delta_ratio)&np.isfinite(q.delta_ratio_tet)].copy()
print('n matched',len(q),'symbols',q.gene.nunique())
relative=q.delta_ratio_tet/np.maximum(q.ratio_wt,.01)
loss=relative.eq(-1)
print('exactly minus one',loss.sum(),'positive hmc_ko',q.loc[loss,'hmc_ko'].gt(0).sum())
assert q.loc[loss,'ratio_ko'].eq(0).all()
for s in ['wt','ko']:
    total=q['mc_'+s]+q['hmc_'+s]
    print(s,'below .01',total.lt(.01).sum(),'boundary',total.between(.009999,.010001).sum())
    assert q.loc[total.lt(.009999),'ratio_'+s].eq(0).all()
    q['unfloored_'+s]=q['hmc_'+s]/total
raw=q.unfloored_ko-q.unfloored_wt
print('median saved',q.delta_ratio_tet.median(),'unfloored diagnostic',raw.median(),'n',raw.notna().sum())
write(pd.DataFrame(dict(n=[len(q)],relative_minus_one=[loss.sum()],with_positive_hm=[q.loc[loss,'hmc_ko'].gt(0).sum()],
                         saved_median=[q.delta_ratio_tet.median()],redivided_median=[raw.median()],with_denominators=[raw.notna().sum()])),HERE/'diagnostic.tsv')
