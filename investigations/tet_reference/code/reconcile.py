# investigations/tet_reference/code/reconcile.py
"""Direct test of deposited versus signed estimates on the very same dyads.
Compare dyad overlap for each mate and both-mate coverage with one mate per strand.
"""
from direct import *
from spatial import BOOT

def one_chr(chrom,q):
    p,x,ev=get_grid(chrom)
    use=np.isfinite(x[:,:,:,0]).all(2)
    valid=use.any(1)&(ev[:,:,0]>=0).all(1)
    # Required in PC and all lab pools. Strand consensus averages matched
    # PC strands exactly as in the regional profile calculations.
    region=indexsets(p[valid],q[q.chrom==chrom])
    keep=list(region)
    ss=use[valid]
    pc=np.where(ss[:,:,None,None],x[valid],0).sum(1,dtype='f8')/ss.sum(1)[:,None,None]
    data={'pc_WT_h':pc[:,2,1],'pc_TK_h':pc[:,3,1],'pc_change_h':pc[:,3,1]-pc[:,2,1],
          'pc_change_m':pc[:,3,0]-pc[:,2,0],'pc_change_s':pc[:,3].sum(1)-pc[:,2].sum(1)}
    for name,i in [('eC',0),('eK',4),('aC',8),('aK',12)]:
        data[name+'_h']=ev[valid,i:i+4,1].mean(1)/1000
    data['ba_change_h']=data['aK_h']-data['aC_h']
    data['ba_stage_h']=data['aC_h']-data['eC_h']
    counts=[]
    for run in ORDER:
        with np.load(K/'full'/run/f'{chrom}.npz') as f:
            counts.append([f[k].reshape(-1,2,2)[valid] for k in ['r1','r2']])
    m=np.stack(counts,axis=-2)
    assert m.shape==(2,valid.sum(),2,6,2)
    records=[]
    for key,raw in [('r1',m[0]),('r2',m[1]),('r1_or_r2',np.where(m[0].any(3,keepdims=True),m[0],m[1]))]:
        dyad=raw.sum(1,dtype='i4')
        pooled=np.stack([dyad[:,0],dyad[:,1],dyad[:,2]+dyad[:,4],dyad[:,3]+dyad[:,5]],axis=1)
        for label,r in [('dyad6',dyad),('dyad4_pool',pooled)]:
            denom=r.sum(2)
            good=(denom>0).all(1)
            value=r[:,:,1]/np.maximum(denom,1)
            methyl=value[:,::2]
            total=value[:,1::2]
            h=total-methyl
            w=h[:,1:].mean(1)
            k=h[:,0]
            shift=k-w
            clip=np.maximum(h,0)
            projected=clip[:,0]-clip[:,1:].mean(1)
            same=dict(**data,
                raw_WT_h=w,raw_TK_h=k,raw_change_h=shift,raw_change_m=methyl[:,0]-methyl[:,1:].mean(1),
                raw_change_s=total[:,0]-total[:,1:].mean(1),
                extra_published=data['pc_change_h']-shift,extra_projection=projected-shift,projected=projected)
            mat=np.column_stack(list(same.values()))
            for (group,win),ids in keep:
                z=ids[good[ids]]
                records.append(dict(mode=key,support=label,chrom=chrom,group=group,window=win,common=len(ids),n=len(z),**dict(zip(same,mat[z].sum(0)))))
    print(chrom,len(records),flush=True)
    return pd.DataFrame(records)

def summarize(z):
    rows=[]
    draws=np.vstack([np.ones(19),BOOT])
    for (mode,support,group),a in z.groupby(['mode','support','group']):
        d={}
        for win,b in a.groupby('window'):
            b=b.set_index('chrom').reindex(AUTO,fill_value=0)
            den=draws@b.n.to_numpy()
            if np.min(den)<=0:continue
            cols=b.columns[6:]
            assert cols[0]=='pc_WT_h'
            d[win]=(100*(draws@b[cols].to_numpy())/den[:,None],int(b.n.sum()),(b.n>0).sum())
        if 'core' in d and 'flank' in d:
            u,v=d['core'],d['flank']
            d['spatial']=(u[0]-v[0],min(u[1],v[1]),min(u[2],v[2]))
        for win,(values,n,blocks) in d.items():
            if n<25:continue
            lo,hi=np.quantile(values[1:],[.025,.975],axis=0) if blocks>=10 and n>=50 else (np.full(len(cols),np.nan),)*2
            for k,l in enumerate(cols):
                rows.append(dict(mode=mode,support=support,group=group,window=win,n=n,blocks=blocks,signal=l,value=values[0,k],lo=lo[k],hi=hi[k]))
    return pd.DataFrame(rows)
if __name__=='__main__':
    q=targets()
    d=pd.concat([one_chr(chrom,q) for chrom in AUTO],ignore_index=True)
    write(d,O/'reconciled_by_chrom.tsv.gz')
    vals=summarize(d)
    print(vals.query("mode=='r1_or_r2' and support=='dyad4_pool' and signal in ['pc_change_h','raw_change_h','extra_projection','ba_change_h'] and group in ['pc_late','pc_early','long_both']").round(3).to_string(index=False))
    write(vals,O/'reconciled.tsv.gz')
