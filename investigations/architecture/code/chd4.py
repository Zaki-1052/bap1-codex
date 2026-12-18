# investigations/architecture/code/chd4.py
"""Fetch small 500 kb matrix blocks from Goodman et al. through hic-straw."""
from common import *
import re,time,gzip,hicstraw
import importlib.metadata as md
B=500000
def pixel(f,c,d,res):
    m=f.getMatrixZoomData(c.removeprefix('chr'),d.removeprefix('chr'),'observed','NONE','BP',res)
    r=m.getRecords(0,int(LENGTH[c]),0,int(LENGTH[d]))
    assert len(r)>0
    x=np.array([p.binX for p in r])
    y=np.array([p.binY for p in r])
    z=np.array([p.counts for p in r])
    assert (x%res==0).all() and (y%res==0).all()
    assert x.min()>=0 and y.min()>=0 and x.max()<LENGTH[c] and y.max()<LENGTH[d]
    assert (z>0).all() and np.array_equal(z,z.astype(int))
    if c==d:assert (y>=x).all()
    return x,y,z
def extract(url,sample):
    f=hicstraw.HiCFile(url)
    assert 'mm10' in f.getGenomeID() and B in f.getResolutions()
    lengths={'chr'+k.name:k.length for k in f.getChromosomes()}
    assert all(lengths[k]==LENGTH[k] for k in AUTOS)
    print(sample,url,f.getResolutions())
    summary=[]
    cache=T/'chd4'
    cache.mkdir(exist_ok=True)
    packed=np.zeros(N*(N+1)//2,dtype='I')
    for a,c in enumerate(AUTOS):
        for b,d in enumerate(AUTOS[a:],a):
            dest=cache/f'{sample}_{c}_{d}.npz'
            if not dest.exists():
                for attempt in range(3):
                    try:
                        x,y,z=pixel(f,c,d,B)
                        audit=np.nan
                        if c==d or b==a+1:
                            xu,yu,zu=pixel(f,c,d,SIZE)
                            audit=zu.sum()
                            # Compare a second published resolution at every cis
                            # pair and adjacent numbered trans chromosome pair.
                            u=np.zeros((200,200))
                            np.add.at(u,(x//SIZE,y//SIZE),z)
                            np.add.at(u,(xu//SIZE,yu//SIZE),-zu)
                            assert (u==0).all(), (c,d,np.abs(u).max(),np.abs(u).sum())
                        i=(x+B)//SIZE+OFF[a]
                        j=(y+B)//SIZE+OFF[b]
                        k=j*(j+1)//2+i
                        assert (j>=i).all()
                        k1,v=np.unique(k,return_inverse=True)
                        z1=np.bincount(v,weights=z)
                        np.savez(dest.with_suffix('.stage.npz'),keys=k1,counts=z1.astype('I'),audit=audit)
                        dest.with_suffix('.stage.npz').replace(dest)
                        break
                    except Exception as e:
                        print('request failed',c,d,repr(e))
                        if attempt==2:raise
                        time.sleep(5)
            with np.load(dest) as q:
                packed[q['keys']]+=q['counts']
                summary.append([sample,c,d,q['counts'].sum(),q['audit'].item(),url])
        print(time.asctime(),sample,c,len(summary),packed.sum())
    np.save(W/(sample+'.npy'),packed)
    return summary
if __name__=='__main__':
    print('python',sys.version,'hic-straw',md.version('hic-straw'))
    data=gzip.open(W/'chd4.soft.gz','rt').read().split('^SAMPLE = ')
    rows=[]
    for text in data:
        if '!Sample_title = Hi-C' not in text:continue
        assert 'developmental stage: P22' in text and 'tissue: Cerebellum' in text
        url=re.search(r'!Sample_supplementary_file_1 = (ftp://\S+\.hic)',text)[1].replace('ftp:','https:')
        sample=Path(url).stem.split('_')[-1]
        assert (sample.startswith('ko') and 'genotype/variation: Chd4 cKO' in text) or (sample.startswith('wt') and 'genotype/variation: control' in text)
        rows+=extract(url,sample)
        write(pd.DataFrame(rows,columns=['sample','chr1','chr2','pairs','check_1mb','url']),'chd4_manifest.tsv')
    assert len(rows)==6*190
