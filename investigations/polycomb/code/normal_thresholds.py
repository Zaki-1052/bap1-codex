# investigations/polycomb/code/normal_thresholds.py
"""Tabulate descriptive normal age-fold thresholds without equating unlike scales.

The source's Fig. 9C rows do not have gene identifiers. These totals do
not pair its entries with the newly measured gene intervals.
"""
import numpy as np
import pandas as pd

from helpers import TAB,read,write


def summarize(name,group,n,x,early_zero=None,late_zero=None):
    values=x[~np.isnan(x)]
    assert len(values)<=n
    return dict(scale=name,group=group,n=n,measured=len(values),positive=(values>0).sum(),
             negative=(values<0).sum(),same=(values==0).sum(),greater_twofold=(values>1).sum(),
             less_half=(values< -1).sum(),median=np.median(values),p10=np.quantile(values,.1),
             p90=np.quantile(values,.9),early_zero=early_zero,late_zero=late_zero)


def main():
    paper=read(TAB/'parmar_9C.tsv.gz')
    assert len(paper)==20994 and paper.notna().all().all()
    assert paper.early.gt(0).all() and paper.late.ge(0).all()
    # A zero numerator has no finite logarithm but is unambiguously below half.
    ratio=(paper.late/paper.early).to_numpy()
    log=np.full(len(paper),-np.inf)
    positive=ratio>0
    log[positive]=np.log2(ratio[positive])
    assert (log>1).sum()==(paper.late>2*paper.early).sum()==526
    result=[summarize('Fig9C','submitted_rows',len(paper),log,0,int((~positive).sum()))]
    d=read(TAB/'coding_methyl_forms.tsv.gz')
    meta=read(TAB/'coding_normal_libraries.tsv')
    models=read(TAB/'coding_normal_models.tsv.gz')
    raw=read(TAB/'coding_normal_counts.tsv.gz')
    picked=raw[(raw.scope=='coding')&(raw['mode']=='map30')].set_index('id',verify_integrity=True).loc[d.id]
    assert len(d)==17936 and meta.condition.tolist()==['P12','P12','P94','P94']
    np.testing.assert_array_equal(d.retained_bp,picked.bp)
    rates=picked[meta.key].to_numpy(dtype='f8')*1.e9/d.retained_bp.to_numpy()[:,None]/meta.map30.to_numpy()
    groups={'all':np.ones(len(d),dtype=bool),'expressed':d.expressed.to_numpy(),
            'long':(d.expressed&d.gene_bp.ge(100000)).to_numpy()}
    for model,q in models.groupby('model'):
        lfc=q.set_index('id',verify_integrity=True).logFC.reindex(d.id).to_numpy()
        for label,use in groups.items():
            result.append(summarize(model,label,int(use.sum()),lfc[use]))
    # Compare all pairs of the two disjoint ages without assuming the same
    # animals or inferring one-to-one relationships between age groups.
    first=rates[:,:2]
    second=rates[:,2:]
    for label,use in groups.items():
        for key,early,late in [('arithmetic_means',first.mean(axis=1),second.mean(axis=1)),
              *[(f'P12_{i+1}_P94_{j+1}',first[:,i],second[:,j]) for i in range(2) for j in range(2)]]:
            z=np.full(len(d),np.nan)
            valid=(early>0)&(late>0)
            z[valid]=np.log2(late[valid]/early[valid])
            z[(early>0)&(late==0)]=-np.inf
            z[(late>0)&(early==0)]=np.inf
            result.append(summarize(key,label,int(use.sum()),z[use],
                 int((early[use]==0).sum()),int((late[use]==0).sum())))
        transformed=np.log2(rates+.025)
        effect=transformed[:,2:].mean(axis=1)-transformed[:,:2].mean(axis=1)
        result.append(summarize('course_density',label,int(use.sum()),effect[use]))
    table=pd.DataFrame(result)
    assert (table.positive+table.negative+table.same==table.measured).all()
    assert np.isfinite(table[['median','p10','p90']].to_numpy()).all()
    print(table[table.group.isin(['submitted_rows','all'])].round(3).to_string(index=False))
    write(table,TAB/'normal_twofold.tsv')


if __name__=='__main__':
    main()

