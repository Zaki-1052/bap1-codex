# investigations/polycomb/code/takei_clusters.py
"""Authenticate the authors' mRNA groups and describe the granule-cell split without assigning age."""
import h5py
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from helpers import TAB,read,write,hash_file
from takei_h5ad import STUDY,SOURCE

KEY=['rep','fov','cellID']
COLUMNS=['nuc_volume(um3)','n_positive','n_nonzero','total_signal','x','y','z']


def recovered():
    q=read(TAB/'takei_mrna_source.tsv')
    assert hash_file(STUDY/SOURCE)==q.sha256.item()
    with h5py.File(STUDY/SOURCE,'r') as h:
        assert h['obs'].attrs['_index']=='cell_name'
        ids=pd.Series(h['obs/cell_name'].asstr()[:])
        d=ids.str.extract(r'^(\d+)_(\d+)_(\d+)-(\d+)$').astype(int)
        d.columns=['fov','cellID','rep','batch_id']
        for name in ['leiden','batch']:
            obj=h['obs/'+name]
            lookup=h[obj.attrs['categories']].asstr()[:].astype(int)
            keys=obj[:]
            assert keys.min()>=0 and keys.max()<len(lookup)
            d[name]=lookup[keys]
        assert d.batch.equals(d.batch_id) and d.rep.equals(d.batch)
        d[['umap_1','umap_2']]=h['obsm/X_umap'][:]
        tags=h['var/geneID'].asstr()[:].tolist()
        a=h['X'][:].astype(float)
        assert h['var'].attrs['_index']=='geneID' and len(tags)==len(set(tags))==49
        assert a.shape==(4156,49) and np.isfinite(a).all()
        print('H5AD matrix',a.shape,'range',a.min(),a.max(),'zero fraction',np.mean(a==0),
              'integer fraction',np.mean(a==np.rint(a)),flush=True)
        print('row totals',np.quantile(a.sum(axis=1),[0,.1,.25,.5,.75,.9,1]),flush=True)
        print('distinct values',len(np.unique(a)),np.unique(a)[:30],flush=True)
    p=pd.read_csv(STUDY/'clustering.csv')
    assert len(d)==len(p) and not d.duplicated(KEY).any()
    z=p.set_index(KEY).loc[pd.MultiIndex.from_frame(d[KEY])].reset_index()
    assert np.array_equal(z[KEY],d[KEY]) and np.array_equal(z[['leiden','batch']],d[['leiden','batch']])
    np.testing.assert_allclose(z[['umap_1','umap_2']],d[['umap_1','umap_2']],atol=1.e-5)
    z['n_positive']=(a>0).sum(axis=1)
    z['n_nonzero']=(a!=0).sum(axis=1)
    z['total_signal']=a.sum(axis=1)
    full=pd.concat([z,pd.DataFrame(a,columns=tags)],axis=1)
    assert full.columns.is_unique
    print('markers',tags)
    return full,tags


def report():
    full,tags=recovered()
    subset=full[full.doublet.eq(0)&full.leiden.isin([0,1])].copy()
    assert len(subset)==2336 and subset.groupby('rep').size().to_list()==[1075,1261]
    print('cluster medians')
    print(subset.groupby(['rep','leiden'])[COLUMNS].median().round(3).to_string())
    write(subset,TAB/'takei_granule_mrna.tsv.gz')
    # Keep field and animal differences visible, irrespective of transcript units.
    means=[];contrasts=[]
    for (rep,fov),d in subset.groupby(['rep','fov']):
        assert set(d.leiden)=={0,1}
        fields=COLUMNS+tags
        x=d[d.leiden.eq(0)]
        y=d[d.leiden.eq(1)]
        for tag in fields:
            pop=d[tag]
            m0=x[tag].mean();m1=y[tag].mean()
            sd=pop.std()
            contrasts.append(dict(rep=rep,fov=fov,n_0=len(x),n_1=len(y),marker=tag,
                     mean0=m0,mean1=m1,mean_diff=m1-m0,sd=sd,standardized=(m1-m0)/sd if sd>0 else np.nan,
                     median0=x[tag].median(),median1=y[tag].median(),zero0=x[tag].eq(0).mean(),zero1=y[tag].eq(0).mean()))
        for p in [x,y]:
            a=dict(rep=rep,fov=fov,n=len(p),leiden=p.leiden.iat[0])
            means.append(dict(**a,**p[COLUMNS].median().to_dict()))
    q=pd.DataFrame(contrasts)
    write(pd.DataFrame(means),TAB/'takei_granule_groups.tsv')
    write(q,TAB/'takei_granule_markers.tsv')
    common=q.groupby(['rep','marker']).standardized.mean().unstack(0)
    assert common.columns.tolist()==[1,2]
    print('cluster 1 minus 0, equally weighted fields, per marker SD')
    print(common.loc[COLUMNS].round(3).to_string())
    z=common.loc[tags]
    mask=np.isfinite(z).all(axis=1)
    print('markers with finite variability',mask.sum(),'larger',z.gt(0).sum().tolist(),'smaller',z.lt(0).sum().tolist(),
          'between-replicate rho',spearmanr(z.loc[mask,1],z.loc[mask,2]).statistic)
    print(z.loc[z.mean(axis=1).sort_values().index].round(3).to_string())


if __name__=='__main__':
    report()
