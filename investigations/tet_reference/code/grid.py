# investigations/tet_reference/code/grid.py
"""Keep both strands of raw bigWig calls. Signed missing sentinel only in memory."""
from common import *
import pyBigWig
from concurrent.futures import ThreadPoolExecutor

T=R/'investigations/tet_reference'
O=T/'results'
B=W/'retained/development/purkinje'
K=W/'retained/tet_reference'
AGES=['p0','p7','adult','tko']

def tracks(age):
    if age=='tko':
        return [one(B,f'3228*.{k}CpG.bw') for k in ('methyl','hydroxymethyl')]
    return [one(B,f'purkinje_{age}_{k}_CpG_merged.bw') for k in ('methyl','hydroxy')]

def load(chrom, files, p):
    for j,f in enumerate(files):
        with pyBigWig.open(str(f)) as bw:
            assert bw.chroms(chrom)==LENGTHS[chrom]
            x=np.asarray(bw.intervals(chrom))
        assert (np.diff(x[:,0])>0).all() and (x[:,1]-x[:,0]==1).all()
        bad=~((x[:,2]>=0)&(x[:,2]<=1))
        if bad.any():print(chrom,f.name,x[bad][:4],bad.sum(),flush=True)
        assert np.isfinite(x[:,2]).all() and x[:,2].min()>=-1e-5 and x[:,2].max()<=1.00001
        if j==0:
            loc=x[:,0].astype('i4')
            q=np.empty((len(x),2),dtype='f4')
        else:
            assert (loc==x[:,0]).all()
        q[:,j]=x[:,2]
        del x
    assert (q.sum(1)<=1.00001).all()
    d=p[:,None]+np.array([0,1],'i4')
    ix=np.searchsorted(d.ravel(),loc)
    good=(ix<len(p)*2)&(d.ravel()[ix.clip(max=len(p)*2-1)]==loc)
    if not good.all():print('mismatch',chrom,files[0],len(good),sum(~good),loc[~good][:10],flush=True)
    if good.mean()<.995: raise ValueError('coordinate convention?')
    return loc,q,ix,good

def rangesum(pos,val,g):
    lo=np.searchsorted(pos,g.start)
    hi=np.searchsorted(pos,g.end)
    cs=np.empty((len(val)+1,val.shape[1]))
    cs[0]=0
    np.cumsum(val,axis=0,out=cs[1:],dtype='f8')
    return hi-lo,cs[hi]-cs[lo]

def pack(chrom):
    with np.load(C/f'{chrom}.npz') as f:
        p=f['pos']
    raw=np.full((len(p),2,4,2),np.nan,dtype='f4')
    rows=[]
    g=read(D/'data/tet_ko_gene_signal.tsv').query('chr==@chrom').copy()
    g.start-=1
    width=(g.end-g.start).to_numpy()
    for k,a in enumerate(AGES):
        loc,q,i,ok=load(chrom,tracks(a),p)
        raw.reshape(-1,4,2)[i[ok],k]=q[ok]
        m,h=q.T
        rows.append(dict(chrom=chrom,age=a,n_reference=len(p),records=len(i),n_off=(~ok).sum(),n_plus=(i[ok]%2==0).sum(),n_both=np.isfinite(raw[:,:,k,0]).all(1).sum(),mean_m=m.mean(dtype='f8'),mean_h=h.mean(dtype='f8'),n_h_zero=(h==0).sum(),n_h_one=(h==1).sum(),n_vertices=((h==1)|((h==0)&((m==0)|(m==1)))).sum()))
        if a in ('adult','tko'):
            name='wt' if a=='adult' else 'ko'
            n,s=rangesum(loc,q,g)
            g['n_'+name]=n
            g['re_mc_'+name],g['re_hmc_'+name]=s.T/width
            g['re_ratio_'+name]=np.divide(s[:,1],s.sum(1),out=np.zeros(len(g)),where=(s.sum(1)/width>=.01))
    same=np.isfinite(raw[:,:,:,0]).all(2)
    for r in rows:
        r.update(n_strands_common=same.sum(),n_dyads_common=same.any(1).sum(),n_dyads_both=same.all(1).sum())
    np.savez(K/f'{chrom}.npz',p=p,raw=raw)
    print(chrom,len(p),same.sum(),same.all(1).sum(),flush=True)
    return pd.DataFrame(rows),g.assign(start=g.start+1)

if __name__=='__main__':
    print('pyBigWig',pyBigWig.__version__)
    with ThreadPoolExecutor(2) as pool:
        qc,g=zip(*pool.map(pack,AUTO))
    write(pd.concat(qc),O/'grid.tsv')
    write(pd.concat(g),O/'legacy_remade.tsv.gz')
