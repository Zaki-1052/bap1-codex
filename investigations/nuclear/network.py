# investigations/nuclear/network.py
"""Compute trans association, trans availability and partner preference in the same contact map."""
from lab25 import *
import bioframe as bf
from scipy.sparse import csr_matrix
from regions import clean
import pyarrow as pa
from itertools import product
import sys

pa.set_cpu_count(1);pa.set_io_thread_count(1)
N=len(AUTO)
TM=CACHE/'network'
TM.mkdir(exist_ok=True)
BASIC=['enh','gene','ac','lab','hgd']
TG=['strong','weak','NC']
SITE=['etv_loss','etv_gain']
LONG=['etv1_tx_loss','etv1_tx_gain','brd4_tx_loss']
SETS=BASIC+TG+SITE+LONG
AGES=['P13','adult']
GRID=REPDIR/'100kb'
CODES={c:i for i,c in enumerate(AUTO)}

def getsets():
    # Union of genomic bases. A repeated transcript or window does not contribute twice.
    sets={k:read(TAB/(k+'_loci.tsv.gz')) for k in BASIC}
    e=sets['enh']
    for g in TG:sets[g]=e.loc[e.group==g]
    a=read(TAB/'etv_ac_loci.tsv.gz')
    for direction in ['loss','gain']:sets['etv_'+direction]=a[a.direction==direction]
    genes=read(TAB/'long_transcripts.tsv.gz')
    for k in LONG:sets[k]=genes[genes.group==k.replace('_tx_','_')]
    assert list(sets)==SETS
    return {k:bf.merge(t[t.autosomal][COLUMNS].copy(),min_dist=0) for k,t in sets.items()}

def annotation(bins,sets,step):
    fractions=np.zeros((len(bins),len(sets)))
    for j,(name,d) in enumerate(sets.items()):
        q=bf.overlap(bins[COLUMNS],d[COLUMNS],how='inner',return_overlap=True,return_index=True)
        width=q.overlap_end-q.overlap_start
        v=np.bincount(q['index'].to_numpy(int),weights=width,minlength=len(bins))
        assert v.sum()==(d.end-d.start).sum() and v.max()<=step
        fractions[:,j]=v/step
    # Three disjoint Etv1 strata subdivide all 195 reference windows.
    np.testing.assert_allclose(fractions[:,0],fractions[:,5:8].sum(axis=1),rtol=1.e-10,atol=1.e-10)
    return fractions

def sources(tag):
    if tag.startswith('public'):
        return [(name,DATA/(name+'.25000.cool'),'KR') for name in IDS[:4]],25000
    if tag=='lab25':
        return [(age+'_'+s,measured(age,s),'GW_ICE') for age,s in product(AGES,SAMP)],25000
    if tag=='lab100':
        return [(age+'_'+s,GRID/age/(s+'.100kb.cool'),'weight') for age,s in product(AGES,SAMP)],100000
    raise ValueError(tag)

def load_bins(f,res,norm):
    assert f.attrs['bin-size']==res and f.attrs['storage-mode']=='symmetric-upper'
    chrnames=[c if c.startswith('chr') else 'chr'+c for c in f['chroms/name'].asstr()[:]]
    assert len(chrnames)==len(set(chrnames))
    lens=dict(zip(chrnames,f['chroms/length'][:]))
    assert all(lens[c]==LENGTHS[c] for c in AUTO)
    rawcode=f['bins/chrom'][:]
    chromosomes=np.array(chrnames)[rawcode]
    d=pd.DataFrame(dict(chrom=chromosomes,start=f['bins/start'][:],end=f['bins/end'][:]))
    assert np.all(d.start%res==0) and not d.duplicated(COLUMNS).any()
    for c in AUTO:
        a=d[d.chrom==c]
        assert np.array_equal(a.start,np.arange(0,LENGTHS[c],res))
        assert np.array_equal(a.end,np.minimum(a.start+res,LENGTHS[c]))
    w=f['bins/'+norm]
    div=bool(w.attrs['divisive_weights'])
    if 'converged' in w.attrs:assert bool(w.attrs['converged'])
    b=w[:].astype(float)
    b[~np.isfinite(b)|(b<=0)]=np.nan
    if div:b=1./b
    m=np.nanmedian(b[d.chrom.isin(AUTO)])
    return d,b/m,div

def masks(tag):
    files,step=sources(tag)
    masks=[]
    trials=[]
    for name,path,norm in files:
        with h5py.File(path,'r') as f:
            d,w,div=load_bins(f,step,norm)
            total=int(f.attrs['sum'])
        if not masks:base=d.copy()
        assert d.equals(base)
        if tag.startswith('public'):
            info=json.loads((TAB/(name+'_25000.json')).read_text())
            assert total==info['total'] and hash_file(path)==info['sha256']
        else:
            ref=read(R/'investigations/contacts/results/map_depth.tsv')
            age,s=name.split('_',1)
            assert total==ref.loc[ref.age.eq(age)&ref['sample'].eq(s),'total'].item()
        ok=np.isfinite(w)&d.chrom.isin(AUTO).to_numpy()
        keep=ok&(w>=.2)&(w<=5)
        masks.append(keep)
        trials.append(dict(study=tag,sample=name,file=str(path),size=path.stat().st_size,
              mtime_ns=path.stat().st_mtime_ns,total=total,normalization=norm,divisive=div,
              autosomal_valid=ok.sum(),within_scale=keep.sum()))
    good=np.all(masks,axis=0)&clean(base).clean.to_numpy()&((base.end-base.start)==step).to_numpy()
    sets=getsets()
    p=annotation(base,sets,step)
    ok=pd.DataFrame(trials)
    ok['common']=good.sum()
    write(ok,TAB/f'{tag}_sources.tsv')
    print(ok[['sample','total','divisive','autosomal_valid','within_scale','common']].to_string(index=False),flush=True)
    n=pd.DataFrame(dict(study=tag,panel=SETS,bp=step*p.sum(axis=0),valid_bp=step*p[good].sum(axis=0),
                occupied=(p>0).sum(axis=0),usable=(p[good]>0).sum(axis=0)))
    print(n.round(1).to_string(index=False),flush=True)
    write(n,TAB/f'{tag}_support.tsv')
    return files,step,base,p,good

def compute_one(h,base,raw_mask,weights,panel,step):
    """Stream a chromosome at a time. Only upper-triangle pixels exist in the source."""
    code=base.chrom.map(CODES).fillna(-1).to_numpy(int)
    n=len(code)
    active=code>=0
    ok=raw_mask&active
    nbin=np.bincount(code[ok],minlength=N)
    assert np.all(nbin>0)
    # Fraction of each bin covered, plus a constant function for algebraic checks.
    names=SETS+['all']
    g=len(names)
    q=np.column_stack([panel,np.ones(n)])*ok[:,None]
    cn=csr_matrix((np.ones(ok.sum()),(np.flatnonzero(ok),code[ok])),shape=(n,N))
    size=cn.T@q
    basis=csr_matrix(q)
    counts={scheme:dict(
          to=np.zeros((n,g)),norm=np.zeros((n,g)),by=np.zeros((n,N)),cis=np.zeros((n,4)),
          matrix=np.zeros((N,N,g,g))) for scheme in weights}
    unmasked=dict(pixels=0,total=0,cis=0,trans=0)
    edges=h['pixels']
    ci=h['indexes/chrom_offset'][:]; ind=h['indexes/bin1_offset'][:]
    assert np.all(ind[1:]>=ind[:-1]) and ind[-1]==h.attrs['nnz']
    ids=[np.flatnonzero(code==c) for c in range(N)]
    for lo,hi in zip(ci[:-1],ci[1:]):
        assert np.all(code[lo:hi]==code[lo])
        c=code[lo]
        sl=slice(ind[lo],ind[hi])
        i=edges['bin1_id'][sl].astype(np.int32)
        j=edges['bin2_id'][sl].astype(np.int32)
        val=edges['count'][sl]
        assert np.all(i>=lo)&np.all(i<hi)&np.all(i<=j)&np.all(val>0)
        same=j<hi
        unmasked['pixels']+=len(val)
        unmasked['total']+=int(np.sum(val,dtype=np.int64))
        unmasked['cis']+=int(np.sum(val[same],dtype=np.int64))
        unmasked['trans']+=int(np.sum(val[~same],dtype=np.int64))
        if c<0:continue
        good=ok[i]&ok[j]
        other=good&~same
        # Local distance bands count incident pairs. The first two diagonals are excluded at all resolutions.
        local=good&same&(j-i>=2)
        a,b=i[local],j[local]
        dist=(b-a)*step
        cat=np.searchsorted([500000,2000000,10000000],dist,side='right')
        v=val[local].astype(float)
        shr=i[other]-lo;col=j[other]
        r=val[other].astype(float)
        del i,j,val,same,other,good
        if not len(r):
            # The final autosome in the map has no later autosomes.
            assert not np.any(ok[hi:])
        for scheme,w in weights.items():
            t=counts[scheme]
            wc=v*w[a]*w[b]
            for k in [a,b]:
                linear=4*(k-lo)+cat
                t['cis'][lo:hi]+=np.bincount(linear,weights=wc,minlength=(hi-lo)*4).reshape(-1,4)
            if not len(r):continue
            u=r*w[shr+lo]*w[col]
            x=csr_matrix((u,(shr,col)),shape=(hi-lo,n),dtype=float)
            assert x.nnz==len(u)
            # Every retained trans pixel contributes to both endpoints.
            q0=basis[lo:hi]
            to=(x@basis).toarray()
            back=(x.T@q0).toarray()
            t['to'][lo:hi]+=to
            t['to']+=back
            t['by'][lo:hi]+=(x@cn).toarray()
            t['by'][:,c]+=back[:,-1]
            # Uniform pair background for O/E averaged over partner bins.
            block=cn.T@back[:,-1]
            factor=np.zeros(N)
            np.divide(nbin[c]*nbin,block,where=block>0,out=factor)
            scale=np.asarray(cn@factor).ravel()
            t['norm']+=back*scale[:,None]
            x.data*=scale[x.indices]
            t['norm'][lo:hi]+=(x@basis).toarray()
            # Preserve every block separately to delete chromosomes and test dependence.
            for j2 in np.flatnonzero(block>0):
                assert c!=j2
                sums=q[ids[j2]].T@back[ids[j2]]
                t['matrix'][j2,c]=sums
                t['matrix'][c,j2]=sums.T
        del shr,col,r
    assert unmasked['pixels']==h.attrs['nnz'] and unmasked['total']==h.attrs['sum']
    if 'cis' in h.attrs:assert int(h.attrs['cis'])==unmasked['cis']
    assert unmasked['cis']+unmasked['trans']==unmasked['total']
    if 'raw' in counts:assert np.isclose(counts['raw']['to'][:,-1].sum()/2,counts['raw']['matrix'][:,:,-1,-1].sum()/2)
    output={}
    for scheme,t in counts.items():
        mat=t['matrix']
        total=mat[:,:,-1,-1]
        assert (total[~np.eye(N,dtype=bool)]>0).all() and np.diag(total).max()==0
        obs=t['to']; marg=t['by']
        np.testing.assert_allclose(marg.sum(axis=1),obs[:,-1],rtol=1e-8,atol=1.e-7)
        np.testing.assert_allclose(q.T@obs,mat.sum(axis=(0,1)),rtol=1e-8,atol=1.e-7)
        np.testing.assert_allclose(cn.T@marg,total,rtol=1e-8,atol=1.e-7)
        block_expect=(total/np.outer(nbin,nbin))@size
        uniform=np.asarray(cn@block_expect)
        ntarget=cn@(size.sum(axis=0)[None,:]-size)
        norm_mean=np.zeros_like(t['norm'])
        np.divide(t['norm'],ntarget,out=norm_mean,where=ntarget>0)
        # Under random partner assignment conditional on the observed trans marginals of
        # each chromosome pair, all rows inherit the partner chromosome's weighted target fraction.
        cond=np.zeros_like(obs)
        for c in range(N):
            kernel=np.zeros((N,g))
            np.divide(mat[c,:,-1,:],total[c,:,None],out=kernel,where=total[c,:,None]>0)
            cond[ids[c]]=marg[ids[c]]@kernel
        np.testing.assert_allclose(cond[:,-1],obs[:,-1],rtol=1.e-8,atol=1.e-7)
        np.testing.assert_allclose((cn.T@cond),cn.T@obs,rtol=1.e-8,atol=1.e-6)
        np.testing.assert_allclose(q[:,-1]@norm_mean[:,-1]/ok.sum(),1.,atol=1.e-7)
        assert np.isfinite(cond).all()
        output[scheme]=(mat,size,dict(observed=obs,expected=uniform,conditional=cond,oe=norm_mean),t['cis'])
    return output,unmasked

def collect(tag,name,path,norm,step,d,features,good):
    target=TM/tag
    target.mkdir(exist_ok=True)
    dest=target/(name+'.parquet')
    blocks=target/(name+'.npz')
    done=target/(name+'.json')
    key=dict(src=str(path),size=path.stat().st_size,mtime_ns=path.stat().st_mtime_ns,normalization=norm,
             version=hash_file(Path(__file__)),panels=hashlib.sha256(features.tobytes()).hexdigest(),
             masks=hashlib.sha256(good.tobytes()).hexdigest())
    if done.is_file():
        meta=json.loads(done.read_text())
        assert meta['key']==key and meta['bins_sha']==hash_file(dest) and meta['blocks_sha']==hash_file(blocks)
        print('verified existing output',tag,name,flush=True)
        return meta['details']
    with h5py.File(path,'r') as h:
        grid,w,div=load_bins(h,step,norm)
        assert grid.equals(d)
        ok=good.copy()
        if tag=='public_unmasked':
            ok=np.isfinite(w)&d.chrom.isin(AUTO).to_numpy()
        weights={'raw':np.ones(len(d)),'balanced':w}
        assert np.all(np.isfinite(w[ok])) and np.all(w[ok]>0)
        print('measure',tag,name,ok.sum(),flush=True)
        obj,stat=compute_one(h,d,ok,weights,features,step)
    out={}
    small={}
    for scheme,(mat,size,signals,cis) in obj.items():
        stat['valid_trans_'+scheme]=mat[:,:,-1,-1].sum()/2
        for value,arr in signals.items():
            for j,g in enumerate(SETS+['all']):
                out[f'{scheme}_{value}_{g}']=arr[ok,j]
        for j,band in enumerate(['near','mid','far','long']):
            out[f'{scheme}_cis_{band}']=cis[ok,j]
        small[scheme]=mat
    cols=pd.DataFrame(out)
    assert np.isfinite(cols.to_numpy()).all()
    bins=d.loc[ok].reset_index(drop=True)
    gcols=pd.DataFrame(features[ok],columns=SETS)
    result=pd.concat([bins,gcols,cols],axis=1)
    result.to_parquet(dest,index=False,compression='zstd')
    np.savez_compressed(blocks,size=size,chrom=AUTO,names=SETS+['all'],**small)
    meta=dict(key=key,bins_sha=hash_file(dest),blocks_sha=hash_file(blocks),
             details=dict(sample=name,n=len(result),bin_size=step,**stat))
    done.write_text(json.dumps(meta,indent=2)+'\n')
    print('done',tag,meta['details'],flush=True)
    return meta['details']

def main(tag,only):
    files,step,d,g,mask=masks(tag)
    jobs=[v for v in files if not only or v[0] in only]
    assert not only or len(jobs)==len(only)
    rows=[]
    for name,path,norm in jobs:rows.append(collect(tag,name,path,norm,step,d,g,mask))
    if not only:
        q=pd.DataFrame(rows)
        write(q,TAB/(tag+'_depth.tsv'))
        print(q.to_string(index=False),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tag',choices=['public','public_unmasked','lab25','lab100'])
    p.add_argument('--only',nargs='+')
    args=p.parse_args()
    main(args.tag,args.only)

