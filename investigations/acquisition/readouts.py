# investigations/acquisition/readouts.py
"""Estimate continuous and directional chromatin changes on fixed autosomal DNA windows."""
from midpoints import *
from trajectory import FOLDS

LABEL=['central','near','flank']
SPANS=np.array([500,1000,3000])
EXTRA={'ring','ring_extra','k4','atac','ac','k27','ub','full_ac','full_ub','me1'}


def libraries(key,verify=False):
    m=read(TAB/f'counts_{key}.tsv')
    s=read(TAB/f'scales_{key}.tsv')
    assert len(m)==len(s[s.scope=='main'])+(key=='base')
    m=m.merge(s[s.scope=='main'][['sample','TMM','TMMwsp']],on='sample',validate='1:1',how='left')
    assert np.array_equal(m.TMM.notna(),m.included)
    if verify:
        for r in m.itertuples():
            assert hash_file(DEST/r.filename)==r.sha256
            assert r.width==STEP
    return m


def genomic_counts(c,start,r,filters):
    """A chromosome row group describes every 250 bp bin, even if that bin had no DNA data."""
    assert np.all(start%N==0)
    idx=start//STEP
    ix=AUTO.index(c)
    table=pq.ParquetFile(DEST/r.filename)
    v=table.read_row_group(ix,columns=filters,use_threads=False)
    assert v.column_names==filters
    vals=v.to_pandas(use_threads=False).to_numpy(dtype='i8')
    assert vals.shape==((LENGTHS[c]+STEP-1)//STEP,len(filters))
    p=np.empty((len(vals)+1,len(filters)),dtype=np.int64)
    p[0]=0
    np.cumsum(vals,axis=0,dtype='i8',out=p[1:])
    assert idx.min()>=7 and idx.max()+9<=len(vals)
    center=p[idx+2]-p[idx]
    near=p[idx+3]-p[idx-1]
    flank=p[idx+9]-p[idx-7]-near
    d=np.stack([center,near,flank],axis=1)
    assert np.all(d>=0) and np.all(center<=near) and d.max()<2**31
    # In addition to the direct fragment checks in midpoints.py, validate bin arithmetic
    # at the two extremes and the largest library-specific near count on this chromosome.
    for j in [0,len(d)-1,near[:,0].argmax()]:
        i=idx[j]
        np.testing.assert_array_equal(center[j],vals[i:i+2].sum(axis=0))
        np.testing.assert_array_equal(near[j],vals[i-1:i+3].sum(axis=0))
        np.testing.assert_array_equal(flank[j],vals[i-7:i-1].sum(0)+vals[i+3:i+9].sum(0))
    return d.astype('i4')


def assay(c,start,meta,filters):
    # Result is tile x windows x filters x library.
    arr=np.stack([genomic_counts(c,start,r,filters) for r in meta.itertuples()],axis=-1)
    assert arr.shape==(len(start),3,len(filters),len(meta))
    return arr


def cmp(y,mut):
    c,m=y[...,~mut],y[...,mut]
    a,b=c.mean(axis=-1),m.mean(axis=-1)
    return np.log2((b+.25)/(a+.25)),np.log2(a+.25),m.min(axis=-1)-c.max(axis=-1)


def summarize(mark,meta,raw,filters):
    ok=meta.included.to_numpy()
    names=meta.loc[ok,'collection'].to_numpy()
    mut=meta.loc[ok,'gt'].eq('mut').to_numpy()
    assert np.sum(mut)*2==len(mut)
    z={}
    for j,f in enumerate(filters):
        y=raw[:,:,j,ok]
        size=meta.loc[ok,f].to_numpy()
        cpm=y*(1.e6/size)
        near=cpm[:,1]
        # Use the same 1 kb scale and offset where we contrast local rates.
        focal=cpm*(1000./SPANS)[None,:,None]
        d,c,gap=cmp(focal,mut)
        if f=='unique':
            z['c']=c[:,1]
            z['d']=d[:,1]
            z['pool']=y[:,1].sum(axis=1,dtype='i4')
            z['strict']=gap[:,1]>0
            z['dc']=d[:,0]
            z['df']=d[:,2]
            z['flank_c']=c[:,2]
            z['mean_log']=np.log2(near[:,mut]+.25).mean(1)-np.log2(near[:,~mut]+.25).mean(1)
            for scale in ['TMM','TMMwsp']:
                a=near/meta.loc[ok,scale].to_numpy()
                z[scale]=cmp(a,mut)[0]
            if mark=='k4':
                both=raw[:,1,j,:]*(1.e6/meta[f].to_numpy())
                z['extra']=cmp(both,meta['gt'].eq('mut').to_numpy())[0]
            for j0,collection in enumerate(np.unique(names)):
                sel=names==collection
                group=mut[sel]
                assert 2*sum(group)==len(group)
                z['d'+str(j0)]=cmp(near[:,sel],group)[0]
                z['c'+str(j0)]=cmp(near[:,sel],group)[1]
                z['all'+str(j0)]=cmp(near[:,sel],group)[2]>0
        else:
            z[f]=d[:,1]
    return {mark+'_'+k:(a.astype('f4') if a.dtype.kind=='f' else a) for k,a in z.items()}


def project(key):
    meta=libraries(key,verify=True)
    print(meta.groupby(['mark','included']).size(),flush=True)
    files=[]
    for c in AUTO:
        t=monotonic()
        x=load(c,['chrom','start','n','clean','wide'],True).query('clean and wide and n>=5')
        start=x.start.to_numpy()
        pack=[x[['chrom','start']].reset_index(drop=True)]
        for mark,lib in meta.groupby('mark',sort=False):
            filters=['unique','q30','proper'] if mark in EXTRA else ['unique']
            y=assay(c,start,lib,filters)
            signals=summarize(mark,lib,y,filters)
            sub=pd.DataFrame(signals)
            assert len(sub)==len(x) and np.isfinite(sub.to_numpy(float)).all()
            pack.append(sub)
        d=pd.concat(pack,axis=1)
        assert d.columns.is_unique
        path=KEEP/'tiles'/f'{c}_{key}.parquet'
        d.to_parquet(path,compression='zstd',index=False)
        print(c,d.shape,round(monotonic()-t,1),flush=True)
        files.append(dict(chrom=c,file=path.name,n=len(d),columns=len(d.columns),bytes=path.stat().st_size,
                          sha256=hash_file(path)))
    write(pd.DataFrame(files),TAB/f'profiles_{key}.tsv')


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('set',choices=['base','me1','ub','full_ac','full_ub'])
    project(p.parse_args().set)
