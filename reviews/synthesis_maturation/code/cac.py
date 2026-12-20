# reviews/synthesis_maturation/code/cac.py
"""Reconstruct profiles of the exact same protected CACs in the adult atlas and laboratory."""
from model import *
import h5py, json
from concurrent.futures import ThreadPoolExecutor
import pyarrow.parquet as pq
from time import monotonic
def read_track(p):
    ref=read(D/'em_counts.tsv').set_index('chrom')
    k=[]
    v=[]
    for i,c in enumerate(CHROM,1):
        z=p[p.chrom==c]
        f=W/'discordance'/f'{c}.h5'
        check(f,ref.at[c,'sha256'])
        with h5py.File(f) as h:
            g=h['CAC']
            pos=g['p'][:].astype('i8')
            assert len(pos)==ref.at[c,'CAC'] and np.all(np.diff(pos)>0)
            keep=mask_points(pos,z.center.to_numpy())
            k.append(i*SHIFT+pos[keep])
            v.append(np.column_stack([g[s][:][keep] for s in ['ctrl','mut']]))
    a=np.concatenate(k)
    b=100.*np.concatenate(v).astype(float)
    assert np.all(np.diff(a)>0) and b.min()>=0 and b.max()<=100
    return a,b

def read_cells(keys):
    m=read(C/'reference_provenance.tsv')
    assert len(m)==391 and m.acc.is_unique and m.cell.is_unique
    # A 256 bp filter limits the lookup to positions in bins with an eligible CAC.
    # Membership is exact after searchsorted even within retained bins.
    bins=np.zeros((20*SHIFT)//256,dtype='?')
    bins[keys//256]=True
    def one(record):
        f=W/'atlas'/f'{record.acc}.parquet'
        check(f,record.product_sha)
        t=pq.read_table(f,filters=[('ctx','in',[1,3])],use_threads=False).to_pandas()
        assert len(t)==record.cac and t.met.sum()==record.mcac and t['cov'].sum()==record.cov_cac
        x=t.ch.to_numpy(dtype='i8')*SHIFT+t.pos.to_numpy(dtype='i8')
        i=bins[x//256].nonzero()[0]
        j=keys.searchsorted(x[i])
        use=keys[j.clip(max=len(keys)-1)]==x[i]
        a=t[['met','cov']].to_numpy()[i[use]]
        return j[use],a,record.acc
    counts=np.zeros((len(keys),len(SOURCES),2),dtype='u2')
    info=[]
    with ThreadPoolExecutor(3) as ex:
        for i,s in enumerate(SOURCES):
            start=monotonic()
            # Local accumulation in 32 bits before compact storage.
            c=np.zeros((len(keys),2),dtype='u4')
            for j,a,acc in ex.map(one,m[m.category==s].itertuples()):
                np.add.at(c,j,a)
                info.append(dict(acc=acc,category=s,observations=len(j),m=a[:,0].sum(),n=a[:,1].sum()))
            assert c.max()<65535 and np.all(c[:,1]>=c[:,0])
            counts[:,i,:]=c
            print(s,'CAC sites',int((c[:,1]>0).sum()),'time',round(monotonic()-start,1))
    manifest=write(info,'atlas_cac_counts.tsv')
    assert set(manifest.acc)==set(m.acc)
    return counts
def generate():
    p,w=definitions()
    # All matched windows, including screens not selected on ubiquitin.
    k,b=read_track(p)
    print(len(k),'distinct lab panel positions')
    counts=read_cells(k)
    np.savez_compressed(KEEP/'selected_cac.npz',keys=k,counts=counts,measured=b,sources=np.array(SOURCES))
    print('retained CAC',check(KEEP/'selected_cac.npz'))
    summarize()

def summarize():
    p,w=definitions()
    with np.load(KEEP/'selected_cac.npz') as t:
        k,b,counts=t['keys'],t['measured'],t['counts']
        np.testing.assert_array_equal(SOURCES,t['sources'])
    output=[]
    records=[]
    for i,c in enumerate(CHROM,1):
        y=p[p.chrom==c]
        lo,hi=k.searchsorted(np.array([i,i+1])*SHIFT)
        pos=k[lo:hi]-i*SHIFT
        refs=point_rates(counts[lo:hi])
        for n in [0,1,7,12]:
            a=np.column_stack([b[lo:hi],refs[:,:n]])
            mask=np.isfinite(a).all(axis=1)
            tag='lab' if not n else f'c{n}'
            output.append(profile(pos,a,y,mask,tag,['ctrl','mut']+SOURCES[:n]))
            records.append(dict(chrom=c,coverage=tag,possible=len(pos),available=mask.sum()))
    write(records,'covered_cac.tsv')
    df=pd.concat(output,ignore_index=True)
    assert not df.duplicated(['row','coverage']).any()
    test=df[df.coverage.eq('lab')].set_index('row')
    worst=0
    for z in BANDS:
        archival=par(D/f'dna_{z}.parquet').set_index('row').loc[test.index]
        np.testing.assert_array_equal(test[z+'_n'],archival.nCAC)
        for g in ['ctrl','mut']:
            x=test[z+'_'+g]
            y=archival['CAC_'+g]
            np.testing.assert_allclose(x,y,rtol=0,atol=1e-5)
            worst=max(worst,np.abs(x-y).max())
    print('all sites checked, max CAC deviation',worst)
    df.to_parquet(KEEP/'cac.parquet',index=False,compression='zstd')
    print('completed',len(df),check(KEEP/'cac.parquet'))
if __name__=='__main__':generate()
