# investigations/sequence/pairs.py
"""Matched sequence pairs. Different libraries supply each side of every product."""
import argparse
from populations import *
from slopes import LABELS
from scipy.stats import t as student

# Changes in T are based on all modified calls. M and H retain their own
# definitions. U is the directly called unmodified fraction.
FORMS=['T','U','M','H']
PAIRS=['TU','MU','HU','HM']
SCORES=['A','B','TM','E1','D1','shift_A','shift_TM','A_resid','rescue_A']
LIMIT=.5
TIME={'P12':(0,1),'adult':(2,3),'normal':(0,2),'mut_age':(1,3)}


def design(y):
    """Four conditions x four observations per condition, in female-1,2 male-1,2 order."""
    v=y.reshape(len(y),4,4,5)
    states=np.stack([v[:,:,:,0],100.-v[:,:,:,0],v[:,:,:,1],v[:,:,:,2]],axis=-1)/100
    assert np.isfinite(states).all() and states.min()>=-1e-9 and states.max()<=1+1e-9
    return states


def lab_pair(v,key):
    if key=='00':
        # No age selection. Use sex-separated, batch-balanced means in all four conditions.
        return (v[:,:,::2]+v[:,:,1::2])/2
    if key=='batch':
        return (v[:,:,:2]+v[:,:,2:])/2
    held=age_indices(*map(int,key))[1]
    return v.reshape(len(v),16,4)[:,held,:]


def variables(z,pairs=PAIRS):
    """2 groups x 2 independent observations x {T,U,M,H}, with dyads in axis 0."""
    forms=z.shape[-1]
    assert z.shape[1:3]==(2,2) and forms in (2,4)
    q=z.transpose(0,2,1,3).reshape(len(z),2,-1)
    factors=[]
    for a,b in pairs:
        i,j=FORMS.index(a),FORMS.index(b)
        factors.extend([z[:,1,:,i]*z[:,0,:,j],z[:,0,:,i]*z[:,1,:,j]])
    return np.concatenate([q,np.stack(factors,axis=-1)],axis=-1)


def group_index(q,window,ok=None,t=LIMIT):
    assert np.all(np.diff(window)>=0)
    good=np.abs(q)>=t
    if t==0:good&=q!=0
    if ok is not None:good&=ok
    locs=[]
    for mask in [q>=t,q<=-t]:
        idx=np.flatnonzero(mask&good)
        rid=window[idx]
        start=np.r_[0,np.flatnonzero(np.diff(rid))+1]
        if not len(idx):return None
        count=np.diff(np.r_[start,len(idx)])
        locs.append((idx,start,count,rid[start]))
    shared,ih,il=np.intersect1d(locs[0][-1],locs[1][-1],assume_unique=True,return_indices=True)
    if not len(shared):return None
    sets=[(j,k,n,i) for (j,k,n,_),i in zip(locs,[ih,il])]
    count_hi=sets[0][2][ih];count_lo=sets[1][2][il]
    return shared,sets,np.stack([count_hi,count_lo],axis=-1)


def class_average(x,sets):
    h=[]
    for idx,start,count,valid in sets:
        a=np.add.reduceat(x[idx],start,axis=0)[valid]/count[valid,None,None]
        h.append(a)
    return h


def across(v,w):
    # With two observations, the low and high sequence classes must use opposite
    # samples. The reversed assignment is retained in the two-product average.
    return (v[:,0]*w[:,1]+v[:,1]*w[:,0])/2


def per_window(hi,lo,pairs=PAIRS,nform=4):
    assert hi.shape==lo.shape and hi.shape[1:]==(2,2*nform+2*len(pairs))
    out={}
    for j in range(nform):
        x=FORMS[j]
        h0=hi[:,:,j];h1=hi[:,:,j+nform]
        l0=lo[:,:,j];l1=lo[:,:,j+nform]
        for name,value in zip(['h0','h1','l0','l1'],[h0,h1,l0,l1]):
            out[x+'_'+name]=value.mean(1)
        out['factor_'+x+'_p']=across(h1,l0)
        out['factor_'+x+'_q']=across(h0,l1)
    for k,name in enumerate(pairs):
        i=2*(nform+k)
        p1,q1=hi[:,:,i],hi[:,:,i+1]
        p2,q2=lo[:,:,i],lo[:,:,i+1]
        out['odds_'+name+'_p']=across(p1,q2)
        out['odds_'+name+'_q']=across(q1,p2)
        for pos,side in [(0,'base'),(1,'end')]:
            a,b=[pos*nform+FORMS.index(x) for x in name]
            out[side+'_'+name+'_p']=across(hi[:,:,a],lo[:,:,b])
            out[side+'_'+name+'_q']=across(hi[:,:,b],lo[:,:,a])
    return out


def sequence_scores(profile,codes,shift):
    _,_,p,_=profile
    x=p[0]
    for j,name in enumerate(LABELS):
        if name in SCORES:yield name,x[codes,j]
    for j in [0,2]:
        yield 'shift_'+LABELS[j],x[shift,j]
    nuisance=x[:,[1,2,3,6,7,8]]
    z=x[:,0]-nuisance@np.linalg.lstsq(nuisance,x[:,0],rcond=None)[0]
    assert np.max(np.abs(z@nuisance))<1e-8
    z/=z.std()
    yield 'A_resid',z[codes]
    yield 'rescue_A',p[pref.STYLES.index('rescue'),codes,0]


def choose(sets,labs):
    return {g:t for (g,k),t in sets.items() if k==labs}


def aggregate(chrom,summary,sets,indices,results):
    selected,subsets,support=indices
    y=np.column_stack(list(results.values()))
    assert y.shape[0]==len(selected) and np.isfinite(y).all()
    for group,flag in sets.items():
        mask=flag[selected]
        if not mask.any():continue
        hi,lo=support[mask].T
        header=dict(chrom=chrom,group=group,available=flag.sum(),windows=mask.sum(),
                    high=hi.sum(),low=lo.sum(),pairs=hi@lo)
        sums=y.sum(0) if mask.all() else y[mask].sum(0)
        yield dict(**header,**summary,**dict(zip(results,sums)))


def stage_lab(chrom,frames,profiles,version):
    x,sets,pos,sub,region,codes,shift,other=prepare(chrom,frames)
    z=laboratory(pos,sub,chrom)
    state=design(z)
    check=(z[:,4::5].min(1)>=5) if version=='depth5' else np.ones(len(z),bool)
    del z
    rows=[]
    for key in ['00','batch','11','12','21','22']:
        sample=choose(sets,'00' if key=='batch' else key)
        if key!='00' and key!='batch':
            sample={k:t for k,t in sample.items() if k!='stable'}
        needed=np.any(np.stack(list(sample.values())),axis=0)[region]&check
        pair=lab_pair(state[needed],key)
        if not len(pair):continue
        ids=region[needed]
        basis={}
        for tag,value in sequence_scores(profiles,codes[needed],shift[needed]):
            if (key=='batch' or version!='main') and tag not in ['A','TM','E1']:continue
            cut=1. if version=='strong' else LIMIT
            indices=group_index(value,ids,t=cut)
            if indices is not None:basis[tag]=indices
        for comp,(a,b) in TIME.items():
            if (key=='batch' or version!='main') and comp not in ['adult','normal']:continue
            data=variables(pair[:,[a,b]])
            for label,indices in basis.items():
                hi,lo=class_average(data,indices[1])
                scores=per_window(hi,lo)
                meta=dict(method=version,population='lab',feature=label,split=key,contrast=comp)
                rows.extend(aggregate(chrom,meta,sample,indices,scores))
    return pd.DataFrame(rows)


def stage_external(chrom,frames,profiles):
    from published import GR,matches,li,gu
    x,sets,pos,sub,region,codes,shift,other=prepare(chrom,frames)
    with np.load(C/(chrom+'.npz')) as z:full=z['pos']
    j=full.searchsorted(pos[sub])
    np.testing.assert_array_equal(full[j],pos[sub])
    target=np.fromfile(GR/(chrom+'_target.bin'),dtype='<i4')
    ix=target.searchsorted(pos[sub])
    np.testing.assert_array_equal(target[ix],pos[sub])
    y,n=li(chrom,j)
    g,ok=gu(chrom,target,ix)
    late=n[:,:4].min(1)>=5
    gu_ok=matches(chrom)[sub]&ok
    contrasts=[('Li39',y[:,:2],y[:,2:4],late),
               ('Li0',(y[:,[4,5]]+y[:,[6,7]]+y[:,[8,9]])/3,y[:,10:12],n[:,4:].min(1)>=2)]
    for k,tag in enumerate(['Gu_a1','Gu_a2','Gu_dN'],1):
        contrasts.append((tag,g[:,:2],g[:,2*k:2*k+2],gu_ok))
    rows=[]
    for comp,left,right,flag in contrasts:
        v=np.stack([left[flag],right[flag]],axis=1)/100
        assert np.isfinite(v).all() and v.min()>=0 and v.max()<=1.
        counts=np.stack([v,1-v],axis=-1)
        pair0=variables(counts,['TU'])
        # Replicate numbers do not imply a biological pairing between groups.
        # Average cross-products over both possible assignments.
        counts[:,1]=counts[:,1,::-1,:].copy()
        pair1=variables(counts,['TU'])
        for name,score in sequence_scores(profiles,codes[flag],shift[flag]):
            if name not in ['A','B','TM','rescue_A','shift_A','D1']:continue
            indices=group_index(score,region[flag])
            if indices is None:continue
            h,l=class_average(pair0,indices[1])
            x0=per_window(h,l,['TU'],2)
            h,l=class_average(pair1,indices[1])
            x1=per_window(h,l,['TU'],2)
            scores={k:(x0[k]+x1[k])/2 for k in x0}
            for key in ['00','11','12','21','22']:
                sample=choose(sets,key)
                meta=dict(method='external',population='dnmt',feature=name,split=key,contrast=comp)
                rows.extend(aggregate(chrom,meta,sample,indices,scores))
    return pd.DataFrame(rows)


def main(mode):
    frames=regions()
    profiles=pref.load()
    allrows=[];receipt=[]
    home=KEEP/('pairs_'+mode)
    home.mkdir(exist_ok=True)
    # File-level checkpoint with exact code hashes and input stage manifests.
    sources=[Path(__file__),Path(__file__).parent/'populations.py',TAB/'profile_hash.tsv',TAB/'grid.tsv',
             tiles.TAB/'tiles.tsv',tiles.TAB/'panel_files.tsv']
    if mode=='external':sources+=[Path(__file__).parent/'published.py',TAB/'cross_assembly.tsv']
    stamp={s.name:hash_file(s) for s in sources}
    for c in AUTO:
        q=monotonic()
        f=home/(c+'.parquet')
        state=f.with_suffix('.json')
        if state.exists():
            h=json.loads(state.read_text())
            assert h['sources']==stamp and h['sha256']==hash_file(f)
            a=pd.read_parquet(f,use_threads=False)
            print('verified',c,flush=True)
        else:
            a=stage_external(c,frames,profiles) if mode=='external' else stage_lab(c,frames,profiles,mode)
            assert len(a)>0 and a.chrom.eq(c).all()
            a.to_parquet(f,compression='zstd',index=False)
            assert a.equals(pd.read_parquet(f,use_threads=False))
            h=dict(chrom=c,sha256=hash_file(f),sources=stamp,rows=len(a))
            state.write_text(json.dumps(h,indent=2)+'\n')
        receipt.append({k:v for k,v in h.items() if k!='sources'})
        allrows.append(a)
        print(mode,c,len(a),round(monotonic()-q,2),flush=True)
    d=pd.concat(allrows,ignore_index=True)
    assert not d.duplicated(['chrom','group','split','contrast','method','feature','population']).any()
    write(d,TAB/('pairs_'+mode+'_chrom.tsv.gz'),float_format='%.13g')
    write(pd.DataFrame(receipt),TAB/('pairs_'+mode+'_files.tsv'))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=['main','depth5','strong','external'])
    main(p.parse_args().stage)
