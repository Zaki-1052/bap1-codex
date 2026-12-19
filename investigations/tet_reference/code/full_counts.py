# investigations/tet_reference/code/full_counts.py
"""Collapse exact raw CpG events on reconstructed fragment endpoints."""
from public_sra import TMP
from grid import *
import sys,time
MODES=['r1','r2','r1_single','r2_single','r1_allpaired','r1_first','r1_last']
def pack(ch,run):
    x=np.fromfile(TMP/(run+'.calls')/(ch+'.ev'),dtype='<u8')
    with np.load(C/f'{ch}.npz') as src:p=src['pos']
    pos=(x>>32).astype('i4')
    i=np.searchsorted(p,pos)
    assert np.array_equal(p[i],pos)
    strand=((x>>31)&1).astype('i4')
    mate=((x>>30)&1).astype('i4')
    loc=2*i+strand
    offset=(x>>25)&31
    insert=(x>>15)&1023
    block=((x>>11)&15).astype('i4')
    call=((x>>10)&1).astype('i4')
    paired=insert>0
    assert (insert<=1000).all() and (insert[paired]>=74).all() and offset.max()<=24
    # Keep first encountered event regardless of call, preserving order.
    dupe_pair=pd.Series(x>>15).duplicated().to_numpy()
    dupe_single=pd.Series(x>>25).duplicated().to_numpy()
    main=paired&~dupe_pair
    flags=[(mate==0)&main,(mate==1)&main,(mate==0)&~dupe_single,(mate==1)&~dupe_single,(mate==0)&paired,(mate==0)&main&(block<8),(mate==0)&main&(block>=8)]
    out={}
    rows=[]
    for name,use in zip(MODES,flags):
        counts=np.bincount(2*loc[use]+call[use],minlength=len(p)*4).reshape(-1,2)
        assert counts.sum()==use.sum() and counts.max()<2**31
        if counts.max()>=65535:print('wide count required',run,ch,name,counts.max(),flush=True)
        out[name]=counts.astype('uint16' if counts.max()<65535 else 'uint32')
        rows.append(dict(run=run,chrom=ch,mode=name,hits=len(pos),events=use.sum(),n_C=call[use].sum(),strands=(counts.sum(1)>0).sum(),dyads=(counts.reshape(-1,4).sum(1)>0).sum(),max_count=counts.sum(1).max()))
    assert np.array_equal(out['r1'],out['r1_first']+out['r1_last'])
    dest=K/'full'/run/f'{ch}.npz'
    np.savez_compressed(dest,**out)
    with np.load(dest) as a:
        for name in MODES:assert np.array_equal(a[name],out[name])
    summary=pd.DataFrame(dict(block=block,mate=mate+1,call=call,paired=paired,kept=main,modified=call*main))
    summary=summary.groupby(['block','mate']).agg(hits=('call','size'),n_C=('call','sum'),paired=('paired','sum'),kept=('kept','sum'),kept_C=('modified','sum')).reset_index().assign(chrom=ch,run=run)
    length=np.bincount(insert[main].astype(int),minlength=1001)
    print(time.ctime(),ch,len(pos),main.sum(),dest.stat().st_size,flush=True)
    return rows,summary,length

def main(run):
    (K/'full'/run).mkdir(exist_ok=True,parents=True)
    rows,stats,lengths=zip(*[pack(ch,run) for ch in AUTO])
    d=pd.DataFrame([r for page in rows for r in page])
    q=pd.concat(stats)
    sizes=np.sum(lengths,axis=0)
    print('total',run,d.groupby('mode')[['events','n_C','strands','dyads']].sum())
    print('fragment sizes',np.searchsorted(np.cumsum(sizes),sizes.sum()*np.array([.01,.1,.25,.5,.75,.9,.99])))
    assert sizes.sum()==q.kept.sum()==d[d['mode'].isin(['r1','r2'])].events.sum()
    write(d,O/f'{run}_counts.tsv')
    write(q,O/f'{run}_blocks.tsv.gz')
    write(pd.DataFrame(dict(length=np.arange(len(sizes)),n=sizes)),O/f'{run}_lengths.tsv')

if __name__=='__main__':main(sys.argv[1])
