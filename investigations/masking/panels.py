# investigations/masking/panels.py
"""Measure hard masking in individual windows and repeat paired evoC estimates on restricted CpG grids."""
import sys
from audit_reference import *
from measure import *
from time import monotonic

MASK_TAB=TAB
MASK_KEEP=KEEP
sys.path.insert(0,str(R/'investigations/ring_dna'))
from joint import load_grid,grid_summary,FORMAT,REGIONS,BIO,LIB
from cross import estimates
TAB=MASK_TAB
KEEP=MASK_KEEP
SUBSETS=['all','unmasked','flanks75','masked']


def locus_table():
    frames=[]
    for name in ['atac','ac','ub','ring','me3']:
        x=pd.read_parquet(W/f'retained/spatial/{name}.parquet',use_threads=False)
        assert x.index.equals(pd.RangeIndex(len(x)))
        frames.append(x[['chrom','center','row','selected','direction','n_core','n_flank']].assign(source=name,i=x.index))
    f=pd.read_parquet(W/'retained/development/frank/anchors.parquet',use_threads=False)
    a=pd.read_parquet(W/'retained/lineage/loci/anchors.parquet',use_threads=False)
    for df in (f,a):assert df.index.equals(pd.RangeIndex(len(df)))
    frames.append(f[['chrom','center']].assign(source='frank',i=f.index,selected=f.clean&f.distal,direction=f.ac_class))
    frames.append(a[['chrom','center']].assign(source='lineage',i=a.index,selected=a.primary,direction=a.ref_type))
    x=pd.concat(frames,ignore_index=True).query('selected').reset_index(drop=True)
    assert (x.center>5000).all() and (x.center+5000<x.chrom.map(LENGTHS)).all()
    r=read(R/'investigations/ring_dna/results/anchors.tsv.gz').rename(columns={'panel':'source'})
    key=['source','row','chrom','center']
    z=x.merge(r[key+['ub_direction','ring_direction','ac_direction','me3_direction','atac_direction']],
              on=key,how='left',validate='many_to_one')
    assert z[key].equals(x[key]) and z.ub_direction.notna().sum()==len(r)
    return z


def mask(c):
    scene=read(TAB/'sequence.tsv').set_index('chrom')
    path=KEEP/f'{c}.npy'
    assert hash_file(path)==scene.loc[c,'packed']
    keep=np.unpackbits(np.load(path),count=LENGTHS[c])
    assert np.count_nonzero(keep)==LENGTHS[c]-scene.loc[c,'N_historical']
    return keep


def sequence(c,loc):
    keep=mask(c)
    cs=np.empty(len(keep)+1,dtype='i4')
    cs[0]=0
    np.cumsum(keep,dtype='i4',out=cs[1:])
    p=loc.center.to_numpy(dtype=int)
    n={'summit_unmasked':keep[p]}
    for w in [75,200,500,2000,5000]:
        n['bases'+str(w)]=cs[p+w+1]-cs[p-w]
    for k in [401,1001,4001,10001]:
        assert np.max(n['bases'+str(k//2)])<=k
    pos,y,g=load_grid(c)
    assert np.min(pos)>75 and np.max(pos)<len(keep)-76
    visible=(keep[pos]&keep[pos+1])>0
    wide=(cs[pos+77]-cs[pos-75])==152
    assert np.all(~wide|visible)
    out={}
    selected=[]
    for key,v in zip(SUBSETS,[np.ones(len(y),bool),visible,wide,~visible]):
        counts,s=grid_summary(pos[v],y[v],p)
        out[key]=s[:,:3,:].astype(np.float32)
        selected.append(dict(chrom=c,grid=key,n=int(v.sum()),ncenter=len(p)))
        for j,region in enumerate(REGIONS[:3]):n[region+'_'+key]=counts[:,j]
    for region in REGIONS[:3]:
        np.testing.assert_array_equal(n[region+'_all'],n[region+'_unmasked']+n[region+'_masked'])
        assert np.all(n[region+'_flanks75']<=n[region+'_unmasked'])
    fs=KEEP/(c+'_grid.npz')
    np.savez_compressed(fs,ids=loc.index.values,samples=LIB,**out)
    print(c,'centers',len(loc),'visible dyads',visible.sum(),len(pos),flush=True)
    return pd.DataFrame(n,index=loc.index),selected,hash_file(fs)


def run():
    x=locus_table()
    print(x.groupby('source').size(),flush=True)
    records=[];props=[]
    for c in AUTO:
        tic=monotonic()
        v,meta,digest=sequence(c,x[x.chrom==c])
        for row in meta:row['sha256']=digest
        records.extend(meta)
        props.append(v)
        print('seconds',round(monotonic()-tic,1),flush=True)
    z=pd.concat(props).sort_index()
    assert z.index.equals(x.index)
    b=pd.concat([x,z],axis=1)
    b.to_parquet(TAB/'locus_mask.parquet',index=False,compression='zstd')
    write(pd.DataFrame(records),TAB/'dna_mask.tsv')
    print(pd.DataFrame(records).groupby('grid').n.sum())


if __name__=='__main__':run()
