# investigations/tet_reference/code/verify_direct.py
"""Recalculate the primary direct contrasts from raw count matrices, independently
of direct.py's interval marking and direct_summary.py's count aggregation.
"""
from grid import *

def audit():
    sites=read(O/'elements.tsv.gz').query("source=='pc' and category=='late'")
    chosen=read(O/'direct_contrasts.tsv.gz').query("group=='pc_late' and subtract=='none' and mode in ['r1','r1_or_r2'] and contrast=='vs_mean' and mark in ['m','s','h'] and window in ['core','flank']")
    summaries={}
    for chrom in AUTO:
        with np.load(K/f'{chrom}.npz') as f:
            p=f['p']
            # Opposite-strand pre-TKO estimates by direct swapped indexing.
            idx=np.arange(len(p)*2)^1
            early=f['raw'][:,:,1].reshape(-1,2)[idx].clip(0)
        centers=np.sort(sites[sites.chrom==chrom].center.values)
        core=overlaps(p,p+1,centers-200,centers+201)
        flank=(overlaps(p,p+1,centers-2000,centers-500)|overlaps(p,p+1,centers+501,centers+2001))&~core
        den=np.searchsorted(p,p+100,side='right')-np.searchsorted(p,p-100,side='left')
        density=np.searchsorted([3,6,10],den,side='right').repeat(2)
        mbin=np.searchsorted([.15,.5,.85],early[:,0],side='right')
        sbin=np.searchsorted([.15,.5,.85],early.sum(1),side='right')
        by={}
        # Deliberately different order from production code.
        for suffix in [300,297,298,299,291,292]:
            with np.load(K/'full'/f'SRR13665{suffix}'/f'{chrom}.npz') as f:
                by[suffix]=(f['r1'],f['r2'])
        for mode in ('r1','r1_or_r2'):
            x=np.stack([r1 if mode=='r1' else np.where((r1.sum(1)==0)[:,None],r2,r1) for r1,r2 in by.values()],axis=1)
            for win,region in [('core',core),('flank',flank)]:
                z=x.reshape(len(p),2,6,2)[region].sum(axis=1)
                measured=z.sum(2)>0
                y=z[measured.all(1)]
                rates=y[:,:,1]/y.sum(2)
                use=region.repeat(2)&np.isfinite(early).all(1)
                # Dataframe grouping by the three baseline bins.
                t=x[use]
                frame=pd.DataFrame(np.column_stack([t[:,:,1],t.sum(2)]),columns=[str(i) for i in range(12)])
                frame=frame.assign(density=density[use],m=mbin[use],s=sbin[use])
                sums=frame.groupby(['density','m','s']).sum()
                summaries.setdefault((mode,win),[]).append((rates,sums))
    out=[]
    for (mode,win),pages in summaries.items():
        rates,sums=zip(*pages)
        d=pd.concat(sums).groupby(level=[0,1,2]).sum().to_numpy()
        d=d[(d[:,6:]>0).all(1)]
        estimate=np.average(d[:,:6]/d[:,6:],axis=0,weights=1/(1/d[:,6:]).sum(1))
        for method,v in [('dyad6',np.concatenate(rates).mean(0)),('p7_none',estimate)]:
            s=v[0]-np.mean(v[1:3])
            m=v[3]-np.mean(v[4:6])
            for mark,val in [('m',m),('s',s),('h',s-m)]:
                expected=chosen[(chosen['mode']==mode)&(chosen.window==win)&(chosen.support==method)&(chosen.mark==mark)].value.item()
                out.append(dict(mode=mode,window=win,support=method,mark=mark,reported=expected,recomputed=val*100,error=abs(val*100-expected)))
    table=pd.DataFrame(out)
    print(table.to_string(index=False))
    assert len(table)==24 and table.error.max()<1e-6
    write(table,O/'direct_checks.tsv')
if __name__=='__main__':audit()
