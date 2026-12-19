# investigations/direction/same_sites.py
"""Do the two strands change together over age, genotype, or reference cell class?

Use the same CpGs throughout each comparison. Positive signed orientation
is toward the strand with higher DNMT3A preference, except in the explicitly
labeled TET control. Products compare measurements in different libraries.
"""
from paired import *

PRIMARY=['both','opposed','TMstrong','Astrong','shift']
THRESHOLDS=[1,3,5]
MAIN=['gain','loss','gain_ac_loss','loss_ac_loss','gain_both','gain_neither']
GROUP=['cohort','coverage','class_name','group']
NORM=['exposure','reference']
AGE_LABELS=['early_mean','late_mean','change','early_gap','late_gap','difference',
             'early_hi','late_hi','hi_difference','early_lo','late_lo','lo_difference',
             'change_extremes','p1_gap','p2_gap','q1_gap','q2_gap','p1_level','p2_level',
             'q1_level','q2_level','p_more','p_less','q_more','q_less','p_equal','q_equal',
             'p_depth_diff','q_depth_diff','p_mean_depth','q_mean_depth',
             'p_forward','p_reverse','q_forward','q_reverse','cross_early','cross_late']
RATIOS={'p_odds':('p_forward','p_reverse'),'q_odds':('q_forward','q_reverse'),
        'age_odds':('cross_late','cross_early')}


def terms(v,n):
    # Rows are sites. Remaining axes are 2 ages x 2 mice x 2 strands.
    # The same genotype comparison is used for reference cKO studies.
    assert v.shape==n.shape and v.shape[1:]==(2,2,2)
    assert n.min()>=1 and v.max()<=1. and v.min()>=0 and np.isfinite(v).all()
    u=v.mean(axis=2)
    high=u[:,:,0]
    low=u[:,:,1]
    diff=100*(high-low)
    average=50*(high+low)
    each=100*(v[:,:,:,0]-v[:,:,:,1])
    level=50*(v[:,:,:,0]+v[:,:,:,1])
    pos=(v[:,:,:,0]*(1-v[:,:,:,1])).mean(axis=2)
    neg=((1-v[:,:,:,0])*v[:,:,:,1]).mean(axis=2)
    np.testing.assert_allclose(diff,100*(pos-neg),atol=1.e-9)
    mean1,mean2=average.T
    t0,t1=diff.T
    a,b=100*high.T
    c,e=100*low.T
    dd=(n[:,:,:,0]-n[:,:,:,1]).mean(axis=2)
    # Extremal indicator among sites where the two library mean estimates
    # separate by at least ten percentage points.
    more=high>low+1.e-11;less=low>high+1.e-11;equal=(~more)&(~less)
    p0,p1=pos.T;q0,q1=neg.T
    frame=np.column_stack([mean1,mean2,mean2-mean1,t0,t1,t1-t0,a,b,b-a,c,e,e-c,
         abs(t1-t0)>=10.-1.e-7,each.reshape(len(v),4),level.reshape(len(v),4),
         more[:,0],less[:,0],more[:,1],less[:,1],equal,dd,n.mean((2,3)),p0,q0,p1,q1,p0*q1,p1*q0])
    assert frame.shape==(len(v),len(AGE_LABELS))
    return frame


def pack(obs):
    # Keep counts, rather than assuming the two strands have equal depth.
    c,n=obs[...,0].astype(float),obs[...,1].astype(float)
    t=np.divide(c,n,out=np.full_like(c,np.nan),where=n>0)
    return np.stack([t,n],axis=-1)


def measure(d,mode):
    if mode in ['WGBS','TAB']:
        v=d[mode]
        if mode=='TAB':v=v.reshape(len(v),4,2,2,2).sum(axis=2,dtype='i8')
        a=pack(v)
        assert a.shape==(len(d['pos']),4,2,2)
        return a.reshape(-1,2,2,2,2),d['exact'].copy()
    if mode=='pilot':
        # Source order is C1 C2 M2 M1. Use C1 C2 M1 M2 so that the 
        # sample-specific estimates have matching labels.
        assert index('pilot')==['ctrl_3139','ctrl_3200','mut_3201','mut_3391']
        a=pack(d['pilot'][:,[0,1,3,2]])
        return a.reshape(-1,2,2,2,2),np.ones(len(a),bool)
    if mode=='Li39':
        records=read(TAB/'files_li_P39.tsv')
        assert list(records.gsm)==pub.LI[:4]
        for r in records.itertuples():
            path=KEEP/'Li'/(r.gsm+'.npz')
            assert hash_file(path)==r.sha256
        results=[]
        for k,c in enumerate(AUTO,1):
            sel=d['chrom']==k
            vals=[]
            for r in records.itertuples():
                with np.load(KEEP/'Li'/(r.gsm+'.npz')) as f:vals.append(f[c][d['grid'][sel]])
            results.append(np.stack(vals,axis=1))
        a=pack(np.concatenate(results))
        return a.reshape(-1,2,2,2,2),np.ones(len(a),bool)
    raise ValueError(mode)


def accumulate(d,values,valid,mode):
    rate=values[...,0]
    depth=values[...,1]
    rows=[]
    groups=d['sets']
    for how,mask,orient,_,_ in classes(d):
        for spec in ['1','3','5','nano','no_high','equalize']:
            if spec!='1' and how not in PRIMARY[:2]:continue
            if mode=='pilot' and spec!='1':continue
            ids=mask&valid&(depth.min((1,2,3))>0)
            if spec in ['3','5']:
                ids&=depth.min((1,2,3))>=int(spec)
            if spec=='no_high':ids&=depth.max((1,2,3))<=30
            if spec=='nano':ids&=d['nano_main']
            if spec=='equalize':
                # Limit to similar opportunities on opposite strands in every library.
                ids&=(np.maximum(depth[:,:,:,0],depth[:,:,:,1])<=
                      2*np.minimum(depth[:,:,:,0],depth[:,:,:,1])).all((1,2))
            idx=np.flatnonzero(ids)
            if not len(idx):continue
            q=orient[idx]
            assert set(q)<=set([-1.,1.])
            flip=q<0
            n=depth[idx];r=rate[idx]
            r[flip]=r[flip,:,:,::-1]
            n[flip]=n[flip,:,:,::-1]
            output=terms(r,n)
            chrom=d['chrom'][idx]
            for (name,split),sel in groups.items():
                if spec!='1' and name not in ['loss','gain']:continue
                take=sel[idx]
                j=chrom[take]-1
                g=output[take]
                sizes=np.bincount(j,minlength=19)
                totals=np.vstack([np.bincount(j,weights=v,minlength=19) for v in g.T]).T
                assert g.shape[0]==sizes.sum()
                for c,s,z in zip(AUTO,sizes,totals):
                    if s==0:continue
                    rows.append(dict(cohort=mode,coverage=spec,class_name=how,group=name,
                                screen=split,chrom=c,n=int(s),**dict(zip(AGE_LABELS,z))))
        print(mode,how,len(rows),flush=True)
    return pd.DataFrame(rows)


def estimates(x):
    n=x[:,:,0]
    stats={name:x[:,:,j+1]/n for j,name in enumerate(AGE_LABELS)}
    np.testing.assert_allclose(stats['difference'],stats['hi_difference']-stats['lo_difference'],atol=1e-8)
    np.testing.assert_allclose(stats['difference'],stats['late_gap']-stats['early_gap'],atol=1e-8)
    np.testing.assert_allclose(stats['change'],(stats['hi_difference']+stats['lo_difference'])/2,atol=1.e-8)
    for k in ['p','q']:
        np.testing.assert_allclose(stats[k+'_more']+stats[k+'_less']+stats[k+'_equal'],1.,atol=1.e-9)
    for name,(u,v) in RATIOS.items():
        if min(stats[u].min(),stats[v].min())>0.:
            stats[name]=np.log2(stats[u]/stats[v])
    return stats


def summarize(q,mode):
    from summarize import ranges
    table=[];ref={};skips=[];by=[]
    index=pd.MultiIndex.from_product([ORDER,AUTO],names=['screen','chrom'])
    for key,obs in q.groupby(GROUP):
        metadata=dict(zip(GROUP,key))
        v=obs.set_index(index.names).reindex(index,fill_value=0)[['n',*AGE_LABELS]].to_numpy()
        bychr=v.reshape(4,19,-1)
        total=bychr.sum(1,keepdims=True)
        raw=np.concatenate([total,total-bychr],axis=1)
        n=raw[:,0,0].astype(int)
        meta=dict(**metadata,n_min=int(n.min()),n_max=int(n.max()))
        if n.min()<100 or raw[:,:,0].min()<50:
            skips.append(dict(**meta,issue='insufficient sites'))
            continue
        stats=estimates(raw)
        ref[key]=stats
        for j,s in enumerate(ORDER):
            count=dict(n=int(n[j]),**{r:int(round(n[j]*stats[r][j,0])) for r in
                ['p_more','p_less','p_equal','q_more','q_less','q_equal']})
            by.append(dict(**metadata,screen=s,**count,
                    **{k:v[j,0] for k,v in stats.items() if k not in count}))
        for label,arr in stats.items():
            table.append(dict(**meta,other='',quantity=label,**ranges(arr)))
        for label in set(RATIOS).difference(stats):
            skips.append(dict(**meta,issue='other probabilities zero for '+label))
    for left,right in [('gain','loss'),('gain_ac_loss','loss_ac_loss'),('gain_both','gain_neither')]:
        for key,stats in ref.items():
            if key[-1]!=left or key[:-1]+(right,) not in ref:continue
            y=ref[key[:-1]+(right,)]
            for label,arr in stats.items():
                if label in y:
                    table.append(dict(**dict(zip(GROUP,key)),other=right,quantity=label,**ranges(arr-y[label])))
    if not table:raise ValueError('no eligible comparisons')
    write(pd.DataFrame(skips,columns=[*GROUP,'n_min','n_max','issue']),TAB/f'same_{mode}_skipped.tsv')
    write(pd.DataFrame(by),TAB/f'same_{mode}_counts.tsv.gz',float_format='%.12g')
    z=pd.DataFrame(table)
    write(z,TAB/f'same_{mode}.tsv.gz',float_format='%.12g')
    shown=z[(z.group.isin(MAIN))&z.class_name.isin(PRIMARY)&z.coverage.eq('1')&z.other.eq('')]
    print(shown.pivot(index=['class_name','group','n_min'],columns='quantity',values='value')[
        ['early_gap','late_gap','difference','hi_difference','lo_difference','change','p_odds','q_odds','age_odds']].round(3).to_string())


def verify():
    """Known age shift, constant dyad-specific strand odds, amplitude attenuation."""
    rng=np.random.default_rng(71031)
    z0=rng.normal(0,.65,(7103,1))
    z1=3+z0
    h=rng.uniform(.2,1.2,len(z0))[:,None]
    g=np.stack([np.column_stack([b+h,b]) for b in (z0,z1)],axis=1)
    v=(1/(1+np.exp(-g)))[:,:,None,:].repeat(2,axis=2)
    m=terms(v,np.full_like(v,70))
    np.testing.assert_allclose(m[:,-2],m[:,-1],atol=1.e-12)
    print('absolute change and log2 ratio',m[:,5].mean(),np.log2(m[:,-1].sum()/m[:,-2].sum()))
    assert m[:,5].mean()<-7
    g[:,1,0]-=.6
    v=(1/(1+np.exp(-g)))[:,:,None,:].repeat(2,axis=2)
    m=terms(v,np.full_like(v,70))
    np.testing.assert_allclose(np.log2(m[:,-1].sum()/m[:,-2].sum()),-.6/np.log(2),atol=1.e-12)
    print('known shift',-.6/np.log(2),'observed',np.log2(m[:,-1].sum()/m[:,-2].sum()))


if __name__=='__main__':
    opt=ArgumentParser()
    opt.add_argument('mode',choices=['WGBS','TAB','pilot','Li39','check'])
    args=opt.parse_args()
    if args.mode=='check':verify()
    else:
        m=args.mode
        case=data(fields=['chrom','pos','masks','depth','he','grid','exact','code','shift','nano_main'],
                  stages=[m] if m!='Li39' else [])
        sample,ok=measure(case,m)
        records=accumulate(case,sample,ok,m)
        write(records,TAB/f'same_{m}_sums.tsv.gz',float_format='%.13g')
        summarize(records,m)
