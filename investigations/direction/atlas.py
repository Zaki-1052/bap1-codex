# investigations/direction/atlas.py
"""Check the same substrate preferences in 391 methylomes from the normal mouse cerebellum.

The retained ALLC rows contain both strands as separate one-based source
calls already converted to zero-based genomic coordinates. No genome-wide
signals are estimated from unobserved positions.
"""
from panel import *
import pyarrow.parquet as pq

COM=R/'investigations/composition/results'
ALLC=W/'retained/atlas'
FOLDER=KEEP/'atlas'
SHIFT=2**28


def inputs():
    man=read(COM/'reference_manifest.tsv')
    checks=read(COM/'reference_provenance.tsv')
    q=man.merge(checks[['acc','cell','category','half','cg','mcg','cov_cg','product_sha']],
                on=['acc','cell','category','half'],validate='1:1')
    assert len(q)==391 and q.acc.is_unique and q.category.nunique()==12
    assert q.category.eq('Granule').sum()==96 and q.groupby('Sample').half.nunique().eq(1).all()
    # Read the current exact 16-sample grid and verify its 500 bp identity
    # against the original coordinates used in the mature-mixture study.
    d=data(fields=['pos','chrom','region'])
    key=d['chrom'].astype('i8')*SHIFT+d['pos']
    assert np.min(np.diff(key))>=2 and max(LENGTHS.values())<SHIFT
    with np.load(ALLC/'dyads/coordinates.npz') as v:
        atlas=v['all_cg'][v['keep']]
    ix=np.searchsorted(atlas,key)
    np.testing.assert_array_equal(atlas[ix],key)
    return q.sort_values('category',key=lambda t:t.ne('Granule'),kind='stable'),key,ix


def extract(row,key):
    file=ALLC/(row.acc+'.parquet')
    assert hash_file(file)==row.product_sha
    raw=pq.read_table(file,filters=[('ctx','in',[0,2])],use_threads=False).to_pandas()
    assert len(raw)==row.cg and raw['met'].sum()==row.mcg and raw['cov'].sum()==row.cov_cg
    strand=(raw.ctx.to_numpy()//2).astype('i4')
    assert set(strand)=={0,1}
    coords=raw.ch.to_numpy('i8')*SHIFT+raw.pos.to_numpy()-strand
    index=np.searchsorted(key,coords)
    valid=(index<len(key))&(key[np.minimum(index,len(key)-1)]==coords)
    i=index[valid]
    encoded=(2*i+strand[valid]).astype('u4')
    counts=raw.loc[valid,['met','cov']].to_numpy('u2')
    assert np.all(counts[:,0]<=counts[:,1]) and counts[:,1].min()>=1
    order=np.argsort(encoded)
    t=encoded[order]
    assert np.all(t[1:]>t[:-1])
    return t,counts[order]


def validate(rows,idx):
    """Reconstruct each previous dyad total from individual retained observations."""
    import h5py
    full=[]
    for (name,half),d in rows.groupby(['category','half']):
        both=np.zeros((len(idx),2,2),'u4')
        for r in d.itertuples():
            with np.load(FOLDER/(r.acc+'.npz')) as f:
                t,m=f['index'],f['counts']
                assert len(t)==r.positions and np.count_nonzero(np.diff(t//2)==0)==r.pairs
                both.reshape(-1,2)[t]+=m
        with h5py.File(ALLC/f'dyads/{name}_{half}.h5','r') as h:
            assert h.attrs['Category']==name and h.attrs['Half']==half and h.attrs['n_cells']==len(d)
            q=h['reads'][:][idx]
        np.testing.assert_array_equal(both.sum(1),q)
        n=both[:,:,1]
        dest=FOLDER/f'{name}_{half}.npz'
        sha=store(dest,dict(counts=both))
        full.append(dict(category=name,half=half,n_cells=len(d),same_nucleus=int(d.pairs.sum()),
                 either=int((n.max(1)>0).sum()),paired=int((n.min(1)>0).sum()),bytes=dest.stat().st_size,sha256=sha))
        print(name,half,len(d),d.pairs.sum(),int((n.min(1)>0).sum()),flush=True)
    return pd.DataFrame(full)


def main():
    FOLDER.mkdir(exist_ok=True,parents=True)
    q,key,ix=inputs()
    extra={p.name:hash_file(p) for p in [Path(__file__),DRIVER,TAB/'common.tsv',
             COM/'reference_manifest.tsv',COM/'reference_provenance.tsv']}
    records=[]
    for j,r in enumerate(q.itertuples()):
        path=FOLDER/(r.acc+'.npz')
        status=path.with_suffix('.json')
        spec=dict(**extra,cell=r.acc,input=r.product_sha)
        if status.exists():
            st=json.loads(status.read_text())
            assert st['signature']==spec and st['entry']['sha256']==hash_file(path)
            row=st['entry']
        else:
            t,z=extract(r,key)
            sha=store(path,dict(index=t,counts=z))
            row=dict(cell=r.cell,category=r.category,acc=r.acc,sample=r.Sample,half=int(r.half),
                     region=r.CEMBARegion,cluster=r.CellGroup,positions=len(t),
                     pairs=int(np.count_nonzero(np.diff(t//2)==0)),coverage=int(z[:,1].sum()),
                     bytes=path.stat().st_size,sha256=sha)
            tmp=status.with_suffix('.partial')
            tmp.write_text(json.dumps(dict(signature=spec,entry=row),indent=2));tmp.replace(status)
        if j%10==0:print(j,row,flush=True)
        records.append(row)
    rows=pd.DataFrame(records)
    check=validate(rows,ix)
    write(rows,TAB/'atlas_counts.tsv')
    write(check,TAB/'atlas_classes.tsv')
    print(check.groupby('category').sum(numeric_only=True),flush=True)


if __name__=='__main__':main()
