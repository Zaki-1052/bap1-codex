# investigations/ring_dna/joint.py
"""Use two summit populations to compare the effects of Bap1 and Dnmt3a perturbations."""
import sys
from time import monotonic
from gu_dyads import GU, RATES, KEEP, TAB, HERE
from measure import *
from regions import clean
sys.path.insert(0,str(R/'investigations/assay_model'))
from pilot import count_matrix

BIO=qc_samples()
assert BIO.stage.tolist()==['P12']*8+['adult']*8
assert BIO.condition.tolist()==(['control']*4+['mutant']*4)*2
assert BIO.sex.tolist()==(['female']*2+['male']*2)*4
assert BIO.batch.tolist()==[3]*8+[1,2]*4
PANELS=['ring','ub']
MARKS=['ring','ub','me3','ac','atac']
REGIONS=['core','near','flank','outer']
FORMAT=['mc','hmc','total']
LIB=[f'{li}_{k}' for li in BIO.sample_id for k in FORMAT]
SAMPLES=['P12_ctrl','P12_mut','adult_ctrl','adult_mut']
GU_NAMES=['WT','a1','a2','dN']


def peak_at(x,y):
    """Non-overlapping full DiffBind intervals. A summit base lies in one or none."""
    answer=np.full(len(x),-1,dtype=int)
    for chrom,i in x.groupby('chrom').indices.items():
        g=y[y.chrom.eq(chrom)].sort_values('start')
        assert (g.start.to_numpy()[1:]>=g.end.to_numpy()[:-1]).all()
        loc=x.center.to_numpy()[i]
        idx=np.searchsorted(g.end,loc,side='right')
        ok=idx<len(g)
        ok[ok]&=g.start.to_numpy()[idx[ok]]<=loc[ok]
        answer[i[ok]]=g.index.to_numpy()[idx[ok]]
    check=x[['chrom','center']].rename(columns={'center':'start'})
    check['end']=check.start+1
    np.testing.assert_array_equal(answer!=-1,overlap_mask(check,y))
    return answer


def panel():
    x=pd.concat([pd.read_parquet(W/f'retained/spatial/{mark}.parquet',use_threads=False).assign(panel=mark) for mark in PANELS],
                ignore_index=True).query('selected').reset_index(drop=True)
    assert x.center.notna().all() and not x.duplicated(['panel','chrom','center']).any()
    assert np.all(x.clean_2k)
    outer=x[['chrom','center']].copy()
    outer['start']=outer.center-5000
    outer['end']=outer.center+5001
    x['clean5']=clean(outer).clean
    for m in MARKS:
        ref=coordinates(m)
        ref=ref[ref.clean]
        idx=peak_at(x,ref)
        common=ref.reindex(idx)
        keep=['source_row','center','direction','Fold','FDR','Conc_ctrl','width']
        common=common[keep].copy()
        common['direction']=common.direction.fillna('none')
        for col in keep:x[m+'_'+col]=common[col].to_numpy()
        if m in PANELS:
            same=x.panel.eq(m)
            np.testing.assert_array_equal(x.loc[same,'direction'],x.loc[same,m+'_direction'])
            np.testing.assert_array_equal(x.loc[same,'row'],idx[same])
    return x


def load_grid(c):
    """Same non-missing cytosines for every sample. Keep modified calls of unknown type."""
    with np.load(C/(c+'.npz')) as f:
        assert np.array_equal(f['sample_id'],BIO.sample_id)
        full=f['pos']
        common=f['rates'].min(axis=(1,2))>=0
    ref=RATES/(c+'.npz')
    chk=read(TAB/'gu_joint.tsv').query('chrom==@c')
    assert hash_file(ref)==chk.sha256.dropna().item()
    with np.load(ref) as f:
        np.testing.assert_array_equal(f['pos'],full[common])
        assert list(f['samples'])==GU
        gu=f['values']
    assert gu.shape==(common.sum(),8)
    keep=np.ones(len(gu),bool)
    max_n=0
    lab=[]
    for stage in ['P12','adult']:
        pos,v=count_matrix(stage,c)
        np.testing.assert_array_equal(pos,full)
        v=v[common]
        den=v[:,:,2].astype(np.int64)+v[:,:,3]
        max_n=max(max_n,den.max())
        keep&=(den>0).all(axis=1)
        a=np.divide(v[:,:,:3],den[...,None],out=np.full((*den.shape,3),np.nan),where=(den>0)[...,None])
        lab.append(a.reshape(len(a),-1))
    aligned=np.column_stack(lab)[keep]*100
    assert np.isfinite(aligned).all() and aligned.min()>=0 and aligned.max()<=100
    assert np.all(aligned[:,0::3]+aligned[:,1::3]<=aligned[:,2::3]+1e-6)
    print(c,'missing from early grid',int((~keep).sum()),'max depth',max_n,flush=True)
    return full[common][keep],aligned,gu[keep]


def grid_summary(pos,d,centers):
    """Disjoint flanks 501..2000 bp. 'near' contains the center and spans ±500 inclusive."""
    results={}
    n=np.zeros((len(centers),len(REGIONS)),dtype=int)
    labels=[(0,200),(0,500),(501,2000),(2001,5000)]
    prefix=np.zeros((len(pos)+1,d.shape[1]),dtype='f8')
    np.cumsum(d,axis=0,out=prefix[1:],dtype='f8')
    for j,(a,b) in enumerate(labels):
        left=pos.searchsorted(centers-b)
        right=pos.searchsorted(centers+b+1)
        z=prefix[right]-prefix[left]
        count=right-left
        if a>0:
            left=pos.searchsorted(centers-(a-1))
            right=pos.searchsorted(centers+a)
            z-=prefix[right]-prefix[left]
            count-=right-left
        assert np.all(count>=0)
        n[:,j]=count
        values=np.divide(z,count[:,None],out=np.full_like(z,np.nan),where=count[:,None]>0)
        assert np.nanmin(values)>-1e-5 and np.nanmax(values)<100+1e-5
        # One center per chromosome, using the original per-CpG values with no prefix sums.
        ix=np.flatnonzero(count>0)[-1]
        mask=(np.abs(pos-centers[ix])>=a)&(np.abs(pos-centers[ix])<=b)
        assert mask.sum()==count[ix]
        np.testing.assert_allclose(values[ix],d[mask].mean(0),atol=1e-5)
        results[REGIONS[j]]=values
    return n,np.stack(list(results.values()),axis=1)


def pack(x):
    start=monotonic()
    n=len(x)
    labels=[]
    lab=np.full((n,len(REGIONS),len(LIB)),np.nan,dtype=np.float32)
    joint=np.full((n,len(REGIONS),len(LIB)+len(GU)),np.nan,dtype=np.float32)
    support=np.zeros((n,len(REGIONS),2),dtype=np.int32)
    for c in AUTO:
        i=np.flatnonzero(x.chrom.eq(c))
        centers=x.center.values[i].astype(np.int64)
        pos,v,g=load_grid(c)
        common=g.min(axis=1)>=0
        labels.append({'chrom':c,'lab':len(pos),'joint':int(common.sum()),'centers':len(i)})
        support[i,:,0],lab[i]=grid_summary(pos,v,centers)
        allvalues=np.column_stack([v[common],g[common].astype('f8')/10])
        support[i,:,1],joint[i]=grid_summary(pos[common],allvalues,centers)
        print(labels[-1],'elapsed',round(monotonic()-start,1),flush=True)
        del pos,v,g,allvalues
    assert (support[:,:,0]>=support[:,:,1]).all()
    for j,k in enumerate(REGIONS):
        s0=support[:,j,0]
        s1=support[:,j,1]
        ix=(s0==s1)&(s1>0)
        np.testing.assert_allclose(joint[ix,j,:len(LIB)],lab[ix,j],atol=2.e-5)
        if k in ['core','flank']:
            diff=x['n_'+k]-s0
            print(k,'n previously observed and now missing',sum(diff))
            assert diff.min()>=0
        x['N_'+k]=s0
        x['gu_N_'+k]=s1
    assert np.isfinite(lab[:,:3]).all()
    m=pd.DataFrame(labels)
    assert m.lab.sum()==18698728 and 11090228-27<=m.joint.sum()<=11090228
    write(m,TAB/'joint_support.tsv')
    f=KEEP/'joint.npz'
    np.savez_compressed(f,lab=lab,joint=joint,n=support,samples=LIB+GU,center=x.center,ref=x.row)
    write(x,TAB/'anchors.tsv.gz')
    write(pd.DataFrame([dict(path=p.name,sha256=hash_file(p),size=p.stat().st_size)
            for p in [f,TAB/'anchors.tsv.gz']]),TAB/'joint_checks.tsv')
    print('complete',n,lab.shape,joint.shape,m.sum(numeric_only=True),flush=True)


def read_set():
    f=KEEP/'joint.npz'
    checks=read(TAB/'joint_checks.tsv').set_index('path')
    for q in (f,TAB/'anchors.tsv.gz'):assert hash_file(q)==checks.loc[q.name,'sha256']
    x=read(TAB/'anchors.tsv.gz',keep_default_na=False,na_values=['NA'])
    with np.load(f) as z:
        np.testing.assert_array_equal(z['center'],x.center)
        np.testing.assert_array_equal(z['ref'],x.row)
        assert list(z['samples'])==LIB+GU
        v=z['lab'].astype(float).reshape(len(x),len(REGIONS),16,3)
        y=z['joint'].astype(float)
        q=y[:,:,:len(LIB)].reshape(v.shape)
        g=y[:,:,len(LIB):]
    return x,v,q,g


if __name__=='__main__':
    data=panel()
    print('N',len(data),flush=True)
    pack(data)
