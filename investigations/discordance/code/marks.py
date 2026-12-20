# investigations/discordance/code/marks.py
"""Recover raw, deduplicated profiles and attach pre-binned CUT&RUN measures on the same support."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys,subprocess,json
import h5py
import pyarrow.parquet as pq
from regions import (ZONES, TAB, BIG, TEMP, boundaries, sum_at, R, W, AUTO,
                     LENGTHS, hash_file, pd, np, read, write)
from common import S

LABEL=W/'retained/opus/ub_composition/labels_50bp.npz'
DEST=BIG/'marks'
TAG=list(ZONES)
RAW=R/'investigations/acquisition/results/counts_base.tsv'

def source_path(name):
    v=Path(name)
    return W/v.relative_to('/data2/codex/work') if v.is_relative_to('/data2/codex/work') else v

def metadata():
    t=read(TEMP/'libraries.tsv').rename(columns={'age':'stage','genotype':'gt','date':'collection'})
    t['kind']='count'
    t['expected']=''
    a=read(RAW)
    a=a[a.mark.isin(['k4','k27','k27_12','ring','atac'])&a.included].copy()
    a['mark']=a.mark.replace({'k27_12':'k27'})
    a['path']=a.file
    a['expected']=a.source
    a['kind']='count'
    bw=read(R/'manifests/chromatin_tracks.tsv')
    b=bw[bw.stage.eq('adult')&(bw.mark.eq('k36me2')|((bw.mark.isin(['z','gst','k36me3']))&bw.role.eq('primary')))].copy()
    b['name']=b.track
    b['path']=[str(S/f'{v}.h5') for v in b.name]
    b['kind']='track'
    b['gt']=b.condition
    b['collection']=b.batch
    b['expected']=''
    meta=pd.concat([t,a,b],ignore_index=True)
    meta['main']=~(meta.name.eq('ATACmut1')|meta.name.eq('ATACctrl1')|meta.role.eq('sensitivity'))
    meta['file']=[str(source_path(v)) for v in meta.path]
    meta=meta[['name','stage','mark','gt','collection','kind','readable_total','main','expected','file']]
    assert meta.name.is_unique and meta["gt"].isin(['ctrl','mut']).all()
    for v in meta.file:assert Path(v).is_file(),v
    print(meta.groupby(['kind','stage','mark','main','gt']).size().unstack())
    write(meta,TAB/'marks.tsv')

def fragment_midpoints(df):
    # Original Opus uses floor(span/2) even when the fragment has even length.
    # Preserve that convention for all new marks. Sort before deduplication.
    x=df.left.to_numpy('i8')
    y=df.span.to_numpy('i8')
    assert np.all(y>0) and np.all(x>=0)
    if (np.diff(x)<0).any() or ((x[1:]==x[:-1])&(y[1:]<y[:-1])).any():
        order=np.lexsort((y,x))
        x,y=x[order],y[order]
    use=np.r_[True,(x[1:]!=x[:-1])|(y[1:]!=y[:-1])]
    return np.sort((x+y//2)[use])

def integrate(path,kind):
    regions=pd.read_parquet(TAB/'regions.parquet')
    arr=np.empty((len(regions),len(TAG)),dtype='int32' if kind=='count' else 'float32')
    raw=kind=='count'
    if raw:
        t=pq.read_table(path,columns=['ch','left','span','mapq'],use_threads=False).to_pandas()
        t=t.loc[t.mapq>=30,['ch','left','span']]
        assert t.ch.between(1,19).all() and t.ch.is_monotonic_increasing
        ix=t.ch.values.searchsorted(np.arange(1,21))
        labels=np.load(LABEL)
    else:
        h=h5py.File(path,'r')
    total=0
    seen=0
    grid=[]
    for j,c in enumerate(AUTO):
        r=regions[regions.chrom==c]
        b=np.concatenate([boundaries(r,key) for key in TAG])
        n=LENGTHS[c]
        if raw:
            p=fragment_midpoints(t.iloc[ix[j]:ix[j+1]])
            assert p[-1]<n
            seen+=len(p)
            lab=labels[f'lab_{c}']
            total+=int((lab[np.minimum(p//50,len(lab)-1)]<7).sum())
            loc=np.searchsorted(p,b)
            prof=loc[:,1]+loc[:,3]-loc[:,0]-loc[:,2]
            grid.append(np.bincount(p//25000,minlength=(n+24999)//25000))
        else:
            x=h[c][:]
            assert len(x)==(n+49)//50
            ix_b=b//50
            integrals=np.r_[0,np.cumsum(x,dtype='f8')*50][ix_b]+(b%50)*x[ix_b]
            prof=integrals[:,1]+integrals[:,3]-integrals[:,0]-integrals[:,2]
            assert prof.min()>-1e-4
            prof=np.maximum(prof,0)/(b[:,1]-b[:,0]+b[:,3]-b[:,2])
        arr[r.index]=prof.reshape(len(TAG),len(r)).T
    if raw:
        labels.close()
        assert np.all(arr>=0)
        np.testing.assert_array_equal(arr[:,:6].sum(axis=1),arr[:,TAG.index('region')])
    else:
        h.close()
        assert np.all(np.isfinite(arr))
    return arr,total,seen,np.concatenate(grid) if grid else np.array([])

def process(name):
    m=read(TAB/'marks.tsv').set_index('name').loc[name]
    dig=hash_file(m.file)
    if isinstance(m.expected,str):assert dig==m.expected
    arr,total,seen,grid=integrate(m.file,m.kind)
    if pd.notna(m.readable_total):
        reference=read(TEMP/'peak_counts.tsv.gz',usecols=[name])[name].to_numpy()
        np.testing.assert_array_equal(arr[:len(reference),TAG.index('full')],reference)
        assert total==m.readable_total,(name,total,m.readable_total)
    dest=DEST/f'{name}.npz'
    np.savez_compressed(dest,values=arr,total=total,seen=seen,grid=grid,zones=TAG)
    record=dict(name=name,sha256=hash_file(dest),source_sha256=dig,readable=total,unique=seen,n=len(arr))
    (DEST/f'{name}.json').write_text(json.dumps(record))
    print(name,seen,total,dig)

def run(name):
    subprocess.run([sys.executable,'-u',__file__,name],check=True)

if __name__=='__main__':
    DEST.mkdir(exist_ok=True)
    if len(sys.argv)==1:
        metadata()
        names=read(TAB/'marks.tsv').name
        with ThreadPoolExecutor(5) as pool:list(pool.map(run,names))
        out=pd.DataFrame([json.loads((DEST/f'{name}.json').read_text()) for name in names])
        write(out,TAB/'marks_qc.tsv')
        print('All counts and checks complete',len(out))
    elif sys.argv[1]=='pilot':
        metadata()
        for name in ['H2AK119ubEarlyCtrl4','adult_k36me2_ctrl_main_1','ATACmut1','H3K27acLateCtrl5','Ring1Bctrl1']:
            run(name)
    else:process(sys.argv[1])
