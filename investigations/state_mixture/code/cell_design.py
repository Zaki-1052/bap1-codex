# investigations/state_mixture/code/cell_design.py
"""Define reference-cell contributions with common support across differentiation time and depth."""
from common import *
from scipy.stats import spearmanr

DIFF = ['P04diff','P07diff','P14diff']


def common_support(cells,time_width,depth_bins):
    # Every retained stratum has measured nuclei in each of the six normal donor-by-age groups.
    t = (cells.Pseudotime_GC/time_width).astype(int) if time_width else np.zeros(len(cells),int)
    depth = pd.qcut(cells.nFrags,depth_bins,labels=False).to_numpy()
    b = pd.Series(np.asarray(t)*depth_bins+depth,index=cells.index)
    counts = pd.crosstab(b,cells.Lib)
    assert counts.shape[1]==6
    frac = counts/counts.sum(0)
    common = frac.min(1)
    target = common/common.sum()
    weight = np.empty(len(cells))
    for lib in counts:
        idx = cells.Lib.eq(lib)
        lookup = (target/counts[lib].replace(0,np.nan)).dropna()
        weight[idx] = b[idx].map(lookup)
    assert np.isfinite(weight).all() and (weight>=0).all()
    checks = cells.assign(bin=b,wt=weight).groupby(['bin','Lib']).wt.sum().unstack(fill_value=0)
    np.testing.assert_allclose(checks,np.broadcast_to(target.to_numpy()[:,None],checks.shape),atol=1.e-12)
    detail = counts.assign(target=target,pooled_min_mass=common.sum()).rename_axis('stratum').reset_index()
    return weight,detail


def run():
    x = positions()
    anchor = x[x.away&x.clear]
    write(anchor[['order']],'anchor_order.tsv')
    path = W/'downloads/lineage/Mouse_Cereb_ATAC_Cell_info.txt'
    assert sha(path)==readtab(LINEAGE/'reference_sources.tsv').set_index('file').loc[path.name,'sha256']
    cells = readtab(path,usecols=['Cell','Lib','Cell_type','Dev_stage','Sex','Pseudotime_GC',
                                'nFrags','TSSEnrichment','DoubletScore','NucleosomeRatio'])
    cells['column'] = np.arange(len(cells))+1
    cells['key_id'] = cells.Lib+':'+cells.Cell_type
    info = class_index().set_index('key_id')
    cells = cells[cells.key_id.isin(info.index)].copy().reset_index(drop=True)
    cells['state'] = cells.key_id.map(info.state)
    assert cells.Cell.is_unique and len(cells)==info.n.sum()
    for key,y in cells.groupby('key_id'):
        v = info.loc[key]
        assert len(y)==v.n and v.depth==y.nFrags.sum() and y.Sex.eq(v.Sex).all()
    cells['w_equal'] = 1./cells.groupby('key_id').Cell.transform('size')
    chosen = cells[cells.state.isin(DIFF)]
    assert chosen.Pseudotime_GC.notna().all() and chosen.Pseudotime_GC.between(0,1).all()
    est = []
    for key,width,n in [('time',.025,1),('coarse',.05,1),('time_depth',.025,3),('depth',None,3)]:
        wt,t = common_support(chosen,width,n)
        cells['w_'+key] = 0.
        cells.loc[chosen.index,'w_'+key] = wt
        est.append(t.assign(context=key))
    # Low and high pseudotime quartiles within nFrags deciles, separately by library.
    cells['w_low'] = cells['w_high'] = 0.
    for key,y in cells[cells.state.isin([*DIFF,'P14mat','P63mat'])].groupby('key_id'):
        for _,g in y.groupby(pd.qcut(y.nFrags,10,labels=False)):
            ids = g.sort_values(['Pseudotime_GC','column']).index
            k = len(g)//4
            assert k>=8
            for col,ii in [('w_low',ids[:k]),('w_high',ids[-k:])]:
                cells.loc[ii,col] = .1/k
    write(pd.concat(est,ignore_index=True),'common_support.tsv')
    summary = []
    for key,q in cells.groupby('key_id'):
        for field in [col for col in cells if col.startswith('w_')]:
            w = q[field].to_numpy()
            if w.sum()==0:
                continue
            assert abs(w.sum()-1)<1.e-10
            t = q.Pseudotime_GC.to_numpy()
            stats = dict(mean_time=w@t,sd_time=np.sqrt(w@(t-w@t)**2)) if np.isfinite(t).all() else {}
            summary.append(dict(key_id=key,state=q.state.iloc[0],Sex=q.Sex.iloc[0],rule=field[2:],
                     present=(w>0).sum(),total=len(w),ess=1./(w@w),max_weight=w.max(),**stats,
                     depth=w@q.nFrags,tsse=w@q.TSSEnrichment,doublets=w@q.DoubletScore,
                     nuc=w@q.NucleosomeRatio))
    summary = pd.DataFrame(summary)
    write(summary,'cell_balance.tsv')
    write(cells,'cell_contributions.tsv.gz')
    print(summary[summary.state.isin(DIFF)&summary.rule.isin(['equal','time','time_depth'])].round(3).to_string(index=False))


if __name__=='__main__':
    run()
