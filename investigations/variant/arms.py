# investigations/variant/arms.py
"""Count endpoint-collapsed, high-MAPQ H2A.Z and ATAC fragments on both sides of an atlas locus."""
from original import *
from argparse import ArgumentParser
import json,pyarrow as pa
sys.path.insert(0,str(R/'investigations/asymmetry'))
from effects import DEST,STORE,BANDS
from itertools import product

pa.set_cpu_count(1);pa.set_io_thread_count(1)
ROOTOUT=W/'retained/variant'
ROOTOUT.mkdir(exist_ok=True)

def sources():
    z=read(RESULT/'bam_metadata.tsv').loc[lambda x:x.mark.eq('z')].copy()
    lib=read(R/'investigations/fragments/results/ATAC_libraries.tsv')
    link=read(R/'investigations/fragments/results/ATAC_track_match.tsv')
    link=link[link.method.eq('proper')].sort_values('pearson',ascending=False).drop_duplicates('sample')
    assert set(lib['sample'])==set(link['sample']) and link.track.nunique()==12
    a=link[['sample','track','gt']].rename(columns={'sample':'name','gt':'condition'})
    a['mark']='atac'
    a['replicate']=a.name.str[-1].astype(int)
    a['flowcell_lane']=a.name.map(lib.set_index('sample').collection_date)
    names=['name','track','condition','mark','replicate','flowcell_lane']
    m=pd.concat([z[names],a[names]],ignore_index=True)
    assert m.name.is_unique and m.track.is_unique
    return m

def query():
    q=[]
    for c in AUTO:
        vals=pd.read_parquet(DEST/(c+'.parquet'),filters=[('reference','=','lineage')],
                      columns=['id','chrom','band','center'],use_threads=False)
        assert vals.chrom.eq(c).all() and not vals.duplicated(['id','band']).any()
        vals['lo']=vals.band.map(lambda j:BANDS[j][0])
        vals['hi']=vals.band.map(lambda j:BANDS[j][1])
        q.append(vals)
    return pd.concat(q,ignore_index=True)

def library(s,loc):
    path=LIB/(s.name+'.parquet')
    ref=json.loads((DATA/(s.name+'_bam.json')).read_text())
    assert hash_file(path)==ref['sha256'] and ref['name']==s.name
    out=ROOTOUT/(s.track+'.parquet')
    desc=out.with_suffix('.json')
    if desc.is_file():
        old=json.loads(desc.read_text())
        assert old['source']==ref['sha256'] and old['sha256']==hash_file(out)
        return old
    fr=pd.read_parquet(path,columns=['ch','left','span','mapq'],use_threads=False)
    assert len(fr)==ref['autosomes']
    counts=np.empty((len(loc),4),np.int32)
    totals=np.zeros(2,dtype='int64')
    for j,c in enumerate(AUTO):
        f=fr[fr.ch==j+1]
        a=f.left.to_numpy(dtype=np.int64)
        n=f.span.to_numpy(dtype=np.int64)
        q=f.mapq.to_numpy()
        dup=(a[:-1]==a[1:])&(n[:-1]==n[1:])
        assert np.all(a[1:]>=a[:-1]) and np.all(q[1:][dup]>=q[:-1][dup])
        center=a+(n-1)//2
        z=loc[loc.chrom==c]
        cen=z.center.to_numpy()
        lo=z.lo.to_numpy()
        hi=z.hi.to_numpy()
        rng=np.random.default_rng(3100+j)
        for u,mask in enumerate([q>=30,(q>=30)&np.r_[~dup,True]]):
            totals[u]+=mask.sum()
            pos=np.sort(center[mask])
            l=pos.searchsorted(cen-lo+1)-pos.searchsorted(cen-hi)
            r=pos.searchsorted(cen+hi+1)-pos.searchsorted(cen+lo)
            counts[z.index,u*2]=l
            counts[z.index,u*2+1]=r
            k=int(rng.choice(len(l)))
            assert np.sum((center[mask]>=cen[k]+lo[k])&(center[mask]<=cen[k]+hi[k]))==r[k]
            assert np.sum((center[mask]>=cen[k]-hi[k])&(center[mask]<=cen[k]-lo[k]))==l[k]
    assert totals[0]==ref['mapq30']
    assert (counts[:,:2]>=counts[:,2:]).all() and counts.min()>=0
    result=pd.concat([loc[['id','band']],pd.DataFrame(counts,columns=['q_left','q_right','u_left','u_right'])],axis=1)
    result.to_parquet(out,index=False,compression='zstd')
    rec=dict(track=s.track,source=ref['sha256'],n=len(result),sha256=hash_file(out),qual=int(totals[0]),unique=int(totals[1]))
    desc.write_text(json.dumps(rec,indent=2)+'\n')
    print(rec,flush=True)
    return rec
def main():
    s=sources()
    loc=query()
    print(len(s),'libraries',len(loc),'arm pairs',flush=True)
    data=[library(r,loc) for r in s.itertuples()]
    write(s.merge(pd.DataFrame(data),on='track',validate='one_to_one'),RESULT/'arm_sources.tsv')
if __name__=='__main__':main()
