# investigations/polycomb/code/takei_thresholds.py
"""Diagnose the additional filtering or grouping behind the archived marker and edge fractions."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from helpers import TAB,read,write
from takei_reference import MEDIAN,FRACTION,CROSSWALK
from takei_rebuild import record,metadata,reference,TYPES,CHANNELS
from takei_spots import CELLS,SPOTS

FIELDS=['leiden','cellID','locus_index','bin_number','n_per_dist(um)','n_rad_score','dbscan_ldp_nbr_allele']


def increment(dest,key,ids,keep,n):
    x=np.bincount(ids[keep],minlength=n)
    if key not in dest:
        dest[key]=x
    else:
        dest[key]+=x


def measure(fields,frame):
    n=len(frame)
    nbin=n//len(TYPES)
    dest={}
    summary=[]
    for rep,fov,path in fields:
        q=pd.read_parquet(path,columns=FIELDS,use_threads=False)
        d=q[q.leiden.isin(CELLS)&q.bin_number.ge(0)].reset_index(drop=True)
        k=d.leiden.map(CELLS).map({t:i for i,t in enumerate(TYPES)})
        ids=(k*nbin+d.bin_number).to_numpy(dtype='i8')
        assert 0<=np.min(ids)<=np.max(ids)<n
        dist=d['n_per_dist(um)'].to_numpy()
        rad=d.n_rad_score.to_numpy()
        allele=d.dbscan_ldp_nbr_allele.to_numpy()
        print('rep',rep,'fov',fov,len(d),'dist',dist.min(),dist.max(),'rad',rad.min(),rad.max(),
              'allele',d.dbscan_ldp_nbr_allele.value_counts(dropna=False).head(9).to_dict(),flush=True)
        # These rows are candidate inclusion masks. The source file names
        # alone do not establish that any of them were used by the authors.
        for label,flag in [('all',np.ones(len(d),bool)),('inside',dist>0),('rad_below_one',rad<1),
                           ('rad_positive',rad>0),('assigned',allele>=0),('assigned_one_based',allele>0),
                           ('primary_two',(allele==0)|(allele==1))]:
            increment(dest,label,ids,flag,n)
        for label,columns in [('probe',['cellID','locus_index']),('allele_probe',['cellID','locus_index','dbscan_ldp_nbr_allele']),
                          ('allele_bin',['cellID','bin_number','dbscan_ldp_nbr_allele'])]:
            occupied=~d.duplicated(columns).to_numpy()
            single=~d.duplicated(columns,keep=False).to_numpy()
            increment(dest,'first_'+label,ids,occupied,n)
            increment(dest,'single_'+label,ids,single,n)
            increment(dest,'first_assigned_'+label,ids,occupied&(allele>=0),n)
        for metric,z in [('spots',d.groupby('cellID').size()),('marked',d.groupby('cellID').locus_index.nunique())]:
            cells=d[['leiden','cellID']].drop_duplicates('cellID').set_index('cellID')
            cells[metric]=z
            for threshold in [1000,2000,2500,3000,4000,5000,6000]:
                v=d.cellID.map(z).ge(threshold).to_numpy()
                increment(dest,f'{metric}_at_least_{threshold}',ids,v,n)
        for key in ['all','assigned','inside']:
            summary.append(dict(rep=rep,fov=fov,key=key,cumulative=int(np.sum(dest[key]))))
    return pd.DataFrame(dest)


def main():
    fields,frame=metadata('both')
    old=reference(MEDIAN,frame)
    frac=reference(FRACTION,frame)
    assembled=reference(record(0),frame)
    a=assembled.spots.to_numpy()
    y=old.edge_total.to_numpy()
    assert np.array_equal(frame.bin_id,assembled.bin_id)
    print('all',a.sum(),'reported edge',y.sum(),'greater',np.sum(a>y),'smaller',np.sum(a<y),'equal',np.sum(a==y))
    implied=[]
    for label in TYPES:
        ix=frame.cell_type.eq(label)
        for source,mass in [('edge',y),('medians',a)]:
            z=mass[ix,None]*frac.loc[ix,CHANNELS].to_numpy()
            error=np.abs(z-np.rint(z))
            implied.append(dict(cell=label,source=source,n=len(z),all_integer=(error.max(axis=1)<1.e-7).sum(),
                            entries=z.size,integer=(error<1.e-7).sum(),worst=error.max()))
    y0=pd.DataFrame(implied)
    print(y0.to_string(index=False),flush=True)
    write(y0,TAB/'takei_fraction_denominators.tsv')
    counts=measure(fields,frame)
    np.testing.assert_array_equal(counts['all'],a)
    diagnostics=[]
    for label in TYPES:
        ix=frame.cell_type.eq(label)
        orig=a[ix];expected=y[ix]
        target=orig-expected
        for key in counts:
            candidates=counts.loc[ix,key].to_numpy()
            delta=candidates-expected
            implied=orig-candidates
            r=spearmanr(target,implied).statistic if np.ptp(implied)>0 else np.nan
            diagnostics.append(dict(cell_type=label,test=key,expected=expected.sum(),observed=candidates.sum(),
                        equal=(delta==0).sum(),larger=(delta>0).sum(),smaller=(delta<0).sum(),
                        max_abs=np.max(np.abs(delta)),l1=np.sum(np.abs(delta)),correlation_removed=r))
    table=pd.DataFrame(diagnostics)
    print(table.sort_values(['cell_type','l1']).groupby('cell_type').head(6).round(4).to_string(index=False))
    write(table,TAB/'takei_fraction_rules.tsv')
    out=pd.concat([frame[['cell_type','bin_id']],old[['edge_total']],counts],axis=1)
    write(out,TAB/'takei_fraction_regions.tsv.gz')


if __name__=='__main__':
    main()
