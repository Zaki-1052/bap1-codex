# investigations/direction/paired.py
"""Strand differences in independent bisulfite assays and the two nanopore mice.

Each statistic is calculated within a CpG. Gains and losses are then
standardized to the same distribution of oriented sequence and, optionally,
the total and H levels from independent measurements. No per-duplex claims.
"""
from panel import *
from scipy.stats import t as student
from collections import defaultdict

ARMS=['gain','loss','gain_minus_loss']
VALUES=['higher','lower','gap','mean','higher_depth','lower_depth','reference_T','reference_H',
        'more','less','equal','A_difference','TM_difference','reference_plus']
DESCRIPTIVE=['eligible','in_matched','effective','mass','motifs','cells','n_higher','n_lower','n_equal']
KEYS=['stage','age','procedure','class_name','animal','screen','omit','arm']
PREFS=['both','opposed','both_2','opposed_2','Astrong','TMstrong','shift']
METHODS=['raw','motif','other10','other5','nano10','lab10','depth3','shared','other_onlyT']
NUMERICAL=['gap','mean','higher','lower','more','less','equal']
AUX=['higher_depth','lower_depth','A_difference','TM_difference','reference_plus','reference_T','reference_H']
CHROM=np.arange(1,20)


def classes(d):
    x=strand_profiles(d['code'])
    alt=strand_profiles(d['shift'])
    assert np.min(d['code'])>=0 and np.min(d['shift'])>=0
    a=x[:,0];t=x[:,2];both=np.sign(a)*t
    for key,k in [('',1),('_2',2)]:
        strong=(np.abs(a)>=k)
        yield 'both'+key,strong&(both>=k/2),np.sign(a),a,t
        yield 'opposed'+key,strong&(both<=-k/2),np.sign(a),a,t
    yield 'Astrong',np.abs(a)>=2,np.sign(a),a,t
    yield 'TMstrong',np.abs(t)>=1,np.sign(t),a,t
    a=alt[:,0];t=alt[:,2]
    yield 'shift',(np.abs(a)>=1)&(np.sign(a)*t>=.5),np.sign(a),a,t


def stats(label,arm,chrom,word,keys,obs,omit,match):
    # Standardize without any tie-breaking. Every site in an occupied
    # stratum has weight min(n_gain,n_loss)/n_arm. Rebuild the matching for
    # each chromosome omission instead of assuming fixed cell weights.
    n=len(arm)
    assert len(word)==len(keys)==len(chrom)==n and obs.shape==(n,len(VALUES))
    assert np.isfinite(obs).all() and set(arm)<={0,1}
    if not n:return
    strata,idx=np.unique(keys,return_inverse=True)
    paired=idx*2+arm
    width=len(strata)*2
    def totals(indices):
        k=paired[indices]
        return np.column_stack([np.bincount(k,minlength=width),
              *[np.bincount(k,weights=arr,minlength=width) for arr in obs[indices].T]]).reshape(-1,2,1+len(VALUES))
    total=totals(slice(None))
    np.testing.assert_array_equal(total[:,:,0].sum(0),np.bincount(arm,minlength=2))
    for c in [0,*omit]:
        count=total if c==0 else total-totals(chrom==c)
        z=count[:,:,0]
        eff=np.repeat(z.min(axis=1,keepdims=True),2,axis=1) if match else z
        if eff.sum(0).min()<=0:continue
        w=np.divide(eff,z,out=np.zeros_like(z),where=z>0)
        mass=eff.sum(0)
        num=(w[:,:,None]*count[:,:,1:]).sum(0)/mass[:,None]
        np.testing.assert_allclose(num[:,2],num[:,0]-num[:,1],atol=1e-8)
        np.testing.assert_allclose(num[:,8:11].sum(1),1.,atol=1e-8)
        if match:
            np.testing.assert_allclose(num[0,11:14],num[1,11:14],atol=1e-9)
            assert mass[0]==mass[1]
        for i,tag in enumerate(ARMS[:2]):
            sel=eff[:,i]>0
            v=count[sel,i,1:]
            info=dict(eligible=int(z[:,i].sum()),in_matched=int(z[sel,i].sum()),mass=mass[i],
                      effective=mass[i]**2/np.sum(w[:,i]*eff[:,i]),cells=int(sel.sum()),
                      motifs=len(np.unique(strata[sel]%4096)),
                      n_higher=int(round(v[:,8].sum())),n_lower=int(round(v[:,9].sum())),n_equal=int(round(v[:,10].sum())))
            assert info['n_higher']+info['n_lower']+info['n_equal']==info['in_matched']
            yield dict(**label,arm=tag,omit=c,**info,**dict(zip(VALUES,num[i])))


def lookup(x,n):
    # The original count ratio may have been round-tripped as a float32.
    # Rounding at 1e-6 of the bin scale retains all exact 10- or 5-point boundaries.
    assert np.isfinite(x).all() and np.min(x)>=0 and np.max(x)<=100.00001
    bin_index=np.floor(np.round(x*n/100.,6)).astype('i4')
    assert bin_index.min()>=0 and bin_index.max()<=n
    return np.minimum(n-1,bin_index)


def he_scores(d):
    q=d['he'].reshape(len(d['pos']),4,2).astype(float)
    n=d['depth'].reshape(q.shape).astype(float)
    m=np.rint(q*n/100.)
    assert np.nanmax(np.abs(m-q*n/100.))<.05 and np.array_equal(np.isfinite(m),n>0)
    return np.divide(100*m,n,out=np.full_like(m,np.nan),where=n>0),n


def ont(d):
    # Each of two adult wild types has two technical runs. Count passing
    # H, M and unmodified calls without using other SAM/bedMethyl categories.
    q=d['nano'].reshape(len(d['pos']),2,2,2,7).sum(axis=2,dtype='i4')
    valid=q[:,:,:,:3].sum(axis=3)
    num=np.stack([q[:,:,:,:2].sum(axis=3),q[:,:,:,0]],axis=-1)
    z=np.divide(100.*num,valid[:,:,:,None],out=np.full_like(num,np.nan,dtype=float),where=valid[:,:,:,None]>0)
    assert (valid[d['nano_main']]>=10).all()
    return z,valid


def measurement(stage,d,m):
    if stage=='nano':
        x,n=ont(d)
        return x[:,m,:,0],n[:,m],d['nano_main'].copy()
    if stage=='TAB':
        v=d['TAB'][:,2*m:2*m+2].sum(1)
    else:
        v=d[stage][:,m]
    c,n=v[:,:,0],v[:,:,1]
    y=np.divide(100.*c,n,out=np.full(c.shape,np.nan),where=n>0)
    ok=n.min(1)>0
    if stage!='pilot':ok&=d['exact']
    assert np.isfinite(y[ok]).all()
    return y,n,ok


def reference(stage,d,m):
    z,depth=he_scores(d)
    nano,calls=ont(d)
    if stage=='nano':
        valid=d['nano_main'].copy()
        other=nano[:,1-m].mean(axis=1)
    elif stage=='pilot':
        # Both pairs of pilot animals were also in adult evoC. The paired
        # comparison uses only DNA from the opposite batch as reference.
        codes=[9,11] if m in [0,3] else [8,10]
        other=d['lab'][:,codes][:,:,[0,2]].astype(float).mean(1)
        valid=np.ones(len(other),bool)
    else:
        k=m^1
        valid=d['exact']&(depth[:,k,:].min(1)>=3)
        other=z[:,k]
    assert np.isfinite(other[valid]).all()
    return other,valid,nano.mean((1,2))


def evaluate(d,stage,animal,m,age,classes_,modes):
    response,depth,ok=measurement(stage,d,m)
    alt,covered,ns=reference(stage,d,m)
    matchable=ok&covered
    own=stage=='pilot'
    splits=[i for i in ORDER if not own or int(i[1])==(2 if m in [0,3] else 1)]
    assignment=np.any([d['sets'][k,s] for s in splits for k in ARMS[:2]],axis=0)
    for cl,strong,orient,a,t in classes_:
        use=strong&matchable&assignment
        if not use.any():continue
        word=d['shift' if cl=='shift' else 'code']
        ids=np.flatnonzero(use)
        side=(orient[ids]<0).astype('i4')
        fav=response[ids,side];unfav=response[ids,1-side]
        q=np.column_stack([fav,unfav,fav-unfav,(fav+unfav)/2,
                 depth[ids,side],depth[ids,1-side],alt[ids],fav>unfav,fav<unfav,fav==unfav,
                 a[ids]*orient[ids],t[ids]*orient[ids],side==0])
        assert np.all(np.isfinite(q))
        for method in modes:
            if cl not in ['both','opposed'] and method not in ['raw','motif','other10']:continue
            mask=np.ones(len(ids),bool)
            if method=='shared':
                mask&=d['nano_main'][ids]
            if method=='depth3':
                mask&=depth[ids].min(1)>=3
            if method=='nano10':
                mask&=d['nano_main'][ids]
            ww=word[ids].astype('i8')
            k=ww.copy()
            if method not in ['raw','motif']:
                ref=alt[ids]
                if method=='nano10':ref=ns[ids]
                if method=='lab10':
                    ref=d['lab'][ids,8:12][:,:,[0,2]].astype(float).mean(1)
                width=20 if method=='other5' else 10
                u,v=lookup(ref[mask],width).T
                k[mask]+=4096*(u if method=='other_onlyT' else (u*width+v))
            assert np.all(k%4096==ww)
            for split in splits:
                tag=dict(stage=stage,age=age,animal=animal,screen=split,procedure=method,class_name=cl)
                gain=d['sets']['gain',split][ids]
                loss=d['sets']['loss',split][ids]
                assert not (gain&loss).any()
                test=mask&(gain|loss)
                yield from stats(tag,loss[test].astype('i4'),d['chrom'][ids][test],ww[test],k[test],
                                 q[test],CHROM,method!='raw')


def summary(records,stage):
    part=records.copy()
    # Form gain minus loss in the same omission and average the overlapping
    # selection masks. Biological samples are always shown separately.
    groups=['stage','age','procedure','class_name','animal']
    out=[];skipped=[]
    for key,p in part.groupby(groups):
        meta=dict(zip(groups,key))
        idx=pd.MultiIndex.from_product([sorted(p.screen.unique()),[0,*CHROM],ARMS[:2]],names=['screen','omit','arm'])
        block=p.set_index(idx.names).reindex(idx)
        if block.gap.isna().any() or len(p.screen.unique())!=(2 if stage=='pilot' else 4):
            skipped.append(dict(**meta,reason='one or more empty cells'))
            continue
        metrics=block[VALUES].to_numpy().reshape(-1,20,2,len(VALUES))
        r=np.concatenate([metrics,(metrics[:,:,0]-metrics[:,:,1])[:,:,None,:]],axis=2)
        est=r.mean(0)
        lo=est[1:]
        err=student.ppf(.975,18)*np.sqrt(18/19*np.sum((lo-lo.mean(0))**2,axis=0))
        n=block[DESCRIPTIVE].to_numpy().reshape(-1,20,2,len(DESCRIPTIVE))
        if n[:,:,:,DESCRIPTIVE.index('mass')].min()<40:
            skipped.append(dict(**meta,reason='shared mass under 40'))
        for j,name in enumerate(ARMS):
            counts={}
            if j<2:
                for k,field in enumerate(DESCRIPTIVE):
                    counts[field+'_min']=n[:,0,j,k].min()
                    counts[field+'_max']=n[:,0,j,k].max()
            for i,col in enumerate(VALUES):
                b=est[0,j,i];e=err[j,i]
                out.append(dict(**meta,arm=name,metric=col,**counts,value=b,lo=b-e,hi=b+e,
                            screen_low=r[:,0,j,i].min(),screen_high=r[:,0,j,i].max(),
                            scarce=n[:,:,:,DESCRIPTIVE.index('mass')].min()<40))
    results=pd.DataFrame(out)
    write(pd.DataFrame(skipped,columns=[*groups,'reason']),TAB/f'strand_{stage}_flags.tsv')
    return results


def run(stage):
    stages=[stage] if stage!='nano' else []
    d=data(stages=stages)
    classes_=list(classes(d))
    assert [k[0] for k in classes_]==PREFS
    mode=METHODS
    if stage=='pilot':mode=['raw','motif','other10']
    if stage=='nano':mode=['raw','motif','other10','other5']
    names=SAMPLES if stage=='pilot' else ['CBM2','CBM3'] if stage=='nano' else ['young1','young2','old1','old2']
    records=[]
    for m,name in enumerate(names):
        age='pilot' if stage=='pilot' else ('8w' if stage=='nano' else ['7w','79w'][m//2])
        start=monotonic()
        a=list(evaluate(d,stage,name,m,age,classes_,mode))
        records+=a
        print(stage,name,len(a),round(monotonic()-start,1),flush=True)
    frame=pd.DataFrame(records)
    assert not frame.duplicated(KEYS).any()
    write(frame,TAB/f'strand_{stage}_omissions.tsv.gz',float_format='%.11g')
    summary_frame=summary(frame,stage)
    write(summary_frame,TAB/f'strand_{stage}.tsv.gz',float_format='%.11g')
    view=summary_frame.query("class_name in ['both','opposed'] and metric=='gap' and procedure in ['other10','motif','raw']")
    print(view.pivot(index=['class_name','age','animal','procedure'],columns='arm',values='value').round(3).to_string())


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('stage',choices=['WGBS','TAB','pilot','nano'])
    run(p.parse_args().stage)
