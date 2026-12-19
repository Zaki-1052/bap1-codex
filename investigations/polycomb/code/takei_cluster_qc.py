# investigations/polycomb/code/takei_cluster_qc.py
"""Characterize the representation of the 49 measured mRNAs and the two granule groups."""
import numpy as np
import pandas as pd
from scipy import stats

from helpers import TAB,read,write
from takei_clusters import recovered,KEY


def main():
    cells,tags=recovered()
    eligible=cells.doublet.eq(0)
    z=cells.loc[eligible].copy()
    matrix=z[tags].to_numpy()
    assert np.min(matrix)>=0
    rows=[]
    for mode,fn in [('stored',lambda a:a),('natural',np.expm1),('base2',lambda a:np.exp2(a)-1)]:
        # Check for a simple log of a normalized vector. These are diagnostics
        # only and do not turn the archived values into counts or raw intensities.
        recovered_values=fn(matrix)
        total=recovered_values.sum(axis=1)
        minimum=np.where(recovered_values>0,recovered_values,np.inf).min(axis=1)
        relative=recovered_values/minimum[:,None]
        discrepancy=np.max(np.abs(relative-np.rint(relative)),axis=1)
        for tag,b in z.groupby('leiden').indices.items():
            v=total[b]
            rows.append(dict(transform=mode,cluster=tag,n=len(v),median=np.median(v),min=np.min(v),max=np.max(v),
                 mean=np.mean(v),sd=np.std(v),constant_fraction=np.mean(np.abs(v-np.median(v))<1.e-3),
                 possible_integer=np.sum(discrepancy[b]<.001),zero_rate=np.mean(recovered_values[b]==0)))
    qc=pd.DataFrame(rows)
    print(qc[qc.cluster.isin([0,1])].round(6).to_string(index=False))
    write(qc,TAB/'takei_granule_scale.tsv')
    # Distinguish a broadly positive cell profile from differences specific to
    # a few markers. This describes the data used in clustering, not an independent test.
    selected=z[z.leiden.isin([0,1])].copy()
    out=[]
    for (rep,fov,cluster),d in selected.groupby(['rep','fov','leiden']):
        a=d[tags].to_numpy()
        row=dict(rep=rep,fov=fov,cluster=cluster,n=len(d),median_positive=d.n_positive.median(),
                 all_positive=d.n_positive.eq(len(tags)).sum(),above40=d.n_positive.ge(40).sum(),
                 below25=d.n_positive.le(25).sum(),nuclear_volume=d['nuc_volume(um3)'].median())
        for gene in ['Gabra6','Reln','Pcp2','Gad1','Aqp4','Eomes']:
            row[gene+'_positive']=d[gene].gt(0).sum()
            row[gene+'_median']=d[gene].median()
        out.append(row)
    table=pd.DataFrame(out)
    write(table,TAB/'takei_granule_distribution.tsv')
    print(table.groupby(['rep','cluster'])[['n','all_positive','above40','below25','Gabra6_positive','Pcp2_positive',
          'Gad1_positive','Aqp4_positive','Eomes_positive']].sum().to_string())
    print('granule summary')
    print(selected.groupby(['rep','leiden'])[['Gabra6','Reln','Pcp2','Gad1','Aqp4','Eomes']].median().round(4).to_string())


if __name__=='__main__':
    main()
