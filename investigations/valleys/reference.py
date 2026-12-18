# investigations/valleys/reference.py
"""QC and annotation of regions discovered in disjoint normal DNA pools."""
from prepare import *
from regions import clean
from itertools import product
from argparse import ArgumentParser
from scipy.stats import t as student

GAP_PATH=L/'workdir/Func_annotation_v2/mm10_gaps.bed'
OTHER=R/'investigations/ring_dna/results'
RING=W/'retained/ring_dna'
CUTS=[30,50]


def md5(f):
    with f.open('rb') as h:return hashlib.file_digest(h,'md5').hexdigest()


def region_check(r,ctrl):
    f=KEEP/'segments'/r.file
    assert md5(f)==r.md5
    a=read(f)
    assert a.chrom.eq(r.chrom).all() and len(a)==r.n
    assert a.start.is_monotonic_increasing and (a.end.values[:-1]<=a.start.values[1:]).all()
    np.testing.assert_allclose(a.pmeth,a.M/a.N)
    j=ORDER.index(r.source)
    ref=ctrl[0]
    coverage=ctrl[2*j+1]
    m=ctrl[2*j+2]
    keep=coverage>=5
    pos=ref[keep]
    i=pos.searchsorted(a.start)
    end=pos.searchsorted(a.end)
    np.testing.assert_array_equal(a.n,end-i)
    np.testing.assert_array_equal(a['first'],pos[i])
    np.testing.assert_array_equal(a['last'],pos[end-1])
    # The package computes the midpoint in one-based space and rounds ties to even.
    A=pos.astype('i8')+1
    start=np.rint((A[np.maximum(0,i-1)]+A[i])/2)-1
    stop=np.rint((A[end-1]+A[np.minimum(len(A)-1,end)])/2)
    np.testing.assert_array_equal(a.start,start)
    np.testing.assert_array_equal(a.end,stop)
    # Because the window ends are included by GenomicRanges, the last base must have the G
    # inside the window to be included in MethylSeekR's reference sequence count.
    np.testing.assert_array_equal(a.cg,ref.searchsorted(a.end-1)-ref.searchsorted(a.start))
    for col,y in [('N',coverage),('M',m)]:
        sums=np.r_[0,np.cumsum(y[keep],dtype='i8')]
        np.testing.assert_array_equal(a[col],sums[end]-sums[i])
    sums=np.r_[0.,np.cumsum(m[keep]/coverage[keep],dtype=float)]
    np.testing.assert_allclose(a.site_mean,(sums[end]-sums[i])/a.n,atol=1e-8)
    a['width']=a.end-a.start
    a['cut']=round(100*r.cut)
    a['source']=r.source
    # A run of low CpGs can bridge long empty stretches if we rely solely on site count.
    a['max_gap']=np.array([np.diff(pos[u:v]).max() for u,v in zip(i,end)])
    a['low_region']=True
    a['umr']=a.type.eq('UMR')
    a['valley']=a.umr & (a.width>=5000) & (a.pmeth<=.15)
    a['dense_valley']=a.valley & (a.max_gap<=1000) & (a.n*1000>=a.width*5)
    a['canyon']=a.umr & (a.width>=3500) & (a.pmeth<=.1) & (a.n*1000>=a.width*5)
    a['long']=a.width.ge(2000)
    assert a.valley.sum()==r.valleys and a.umr.sum()==r.umrs
    return a


def collect(test):
    manifest=read(TAB/('segments_check.tsv' if test else 'segments_all.tsv'))
    assert manifest.implementation.unique().item()==md5(HERE/'segment.R')
    assert manifest.input.unique().item()==md5(TAB/'controls.tsv')
    groups=read(TAB/'controls.tsv')
    cols=['chrom','source','cut']
    assert not manifest.duplicated(cols).any() and len(manifest)==(8 if test else 152)
    print('gap file',GAP_PATH,hash_file(GAP_PATH),flush=True)
    fragments=[]
    for c,g in manifest.groupby('chrom'):
        p=KEEP/'controls'/(c+'.bin')
        assert hash_file(p)==groups[groups.chrom==c].sha256.unique().item()
        ctrl=np.fromfile(p,dtype='<i4').reshape(9,-1)
        w=pd.concat([region_check(r,ctrl) for r in g.itertuples()],ignore_index=True)
        fragments.append(w)
        print(c,len(w),'valley',int(w.valley.sum()),flush=True)
    v=pd.concat(fragments,ignore_index=True)
    v=clean(v)
    v['gaps']=overlap_mask(v,bed(GAP_PATH))
    v['eligible']=v.clean&~v.gaps
    v['id']=np.arange(len(v))
    summary=v.groupby(['source','cut','eligible']).agg(segments=('id','size'),umrs=('umr','sum'),
           valleys=('valley','sum'),dense=('dense_valley','sum'),canyon=('canyon','sum'),bp=('width','sum')).reset_index()
    print(summary.to_string(index=False))
    if test:return
    output=KEEP/'regions.parquet'
    v.to_parquet(output,compression='zstd',index=False)
    print('regions',hash_file(output))
    write(summary,TAB/'region_counts.tsv')
    write(v[v.valley|v.canyon],TAB/'long_low.tsv.gz',float_format='%.10g')


def assignments(x,v):
    """Distance to nearest edge and identity of containing region in one control segmentation."""
    features={}
    for field in ['low_region','umr','valley','canyon','dense_valley','long']:
        index=np.full(len(x),-1,dtype=np.int32)
        dist=np.full(len(x),-1,dtype=np.int32)
        for c,i in x.groupby('chrom').indices.items():
            r=v[v.chrom.eq(c)&v[field]].sort_values('start')
            if not len(r):continue
            loc=x.center.to_numpy()[i]
            k=r.end.values.searchsorted(loc,side='right')
            sel=k<len(r)
            sel[sel]&=r.start.values[k[sel]]<=loc[sel]
            index[i[sel]]=r.id.values[k[sel]]
            edges=np.sort(np.r_[r.start,r.end-1])
            j=edges.searchsorted(loc)
            dist[i]=np.minimum(np.abs(loc-edges[np.maximum(0,j-1)]),np.abs(loc-edges[np.minimum(j,len(edges)-1)]))
        assert np.all(dist>=0),(field,v.source.unique(),x.chrom[dist<0].unique())
        features[field]=index
        features['edge_'+field]=dist
    return pd.DataFrame(features)


def annotate():
    x=read(OTHER/'anchors.tsv.gz')
    v=pd.read_parquet(KEEP/'regions.parquet',use_threads=False)
    v=v[v.eligible]
    out=[]
    for (source,cut),q in v.groupby(['source','cut']):
        w=assignments(x,q)
        w=w.assign(source=source,cut=cut,i=x.index)
        assert (w.loc[w.valley.ge(0),'low_region']==w.loc[w.valley.ge(0),'valley']).all()
        out.append(w)
    w=pd.concat(out,ignore_index=True)
    assert len(w)==len(x)*8
    w.to_parquet(TAB/'assignments.parquet',index=False,compression='zstd')
    print('mapped',len(w),hash_file(TAB/'assignments.parquet'))


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('mode',choices=['check','all','map'])
    key=p.parse_args().mode
    if key=='map':annotate()
    else:collect(key=='check')
