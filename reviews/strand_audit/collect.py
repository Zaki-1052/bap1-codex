# reviews/strand_audit/collect.py
"""Rebuild paired-strand pilot WGBS calls from six-column Bismark cov."""
import os,sys,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import pysam
import pyarrow as pa
pa.set_cpu_count(1)
pa.set_io_thread_count(1)

R=Path(os.environ['RESEARCH'])
W=Path(os.environ['WORK'])
Q=W/'retained'
K=Q/'strand_audit'
D=R/'investigations'
A=[f'chr{i}' for i in range(1,20)]
IDS=['ctrl_3139','mut_3391','ctrl_3200','mut_3201']
def tab(f):
    return pd.read_table(f)
def check(f,h=None):
    with open(f,'rb') as file:
        digest=hashlib.file_digest(file,'sha256').hexdigest()
    print(f,digest)
    if h is not None: assert digest==h
def pilot():
    m=tab(R/'results/core/wgbs_samples.tsv').set_index('sample_id')
    qc=tab(Path(os.environ['REPOS'])/'mariner_hi-c/biomodal/qc-compare/wgbs/bismark/summary/bismark_summary_report.txt')
    for sample in IDS:
        source=m.loc[sample]
        check(source.file,source.sha256)
        cov=pd.read_table(source.file,names=['chr','start','end','pct','m','u'],
                          dtype={'chr':'category','start':'int32','end':'int32','m':'int32','u':'int32'})
        assert len(cov)==source.n_rows and (cov.start==cov.end).all()
        assert cov[['m','u']].min().min()>=0
        np.testing.assert_allclose(cov.pct,100.*cov.m/(cov.m+cov.u),atol=1e-6,rtol=0)
        q=qc[qc.File.str.contains(sample)].iloc[0]
        print(sample,'m/u totals',cov.m.sum(),cov.u.sum(),q['Methylated CpGs'],q['Unmethylated CpGs'])
        for chrom,df in cov.groupby('chr',observed=True):
            if chrom in A:
                assert df.start.is_unique
                np.savez_compressed(K/f'{chrom}.{sample}.npz',pos=df.start.to_numpy()-1,m=df.m,u=df.u)
        print(sample,'autosomal records',cov.chr.isin(A).sum())
        del cov

def combine():
    out=[]
    grid=tab(D/'sequence/results/grid.tsv').set_index('chrom')
    tiles=tab(D/'acquisition/results/tiles.tsv').set_index('chrom')
    check(Q/'sequence/profiles.npz',tab(D/'sequence/results/profile_hash.tsv').sha256[0])
    profile=np.load(Q/'sequence/profiles.npz')
    labels=[f'{e}{a}' for a in (2,1) for e in (1,2)]
    calls=['gain'+k for k in labels]+['loss'+k for k in labels]
    target=D/'acquisition/results/windows.parquet'
    check(target)
    called=pd.read_parquet(target,columns=['chrom','start','repeats_bp']+calls,use_threads=False)
    with pysam.FastaFile(str(W/'reference_data/mm10.fa')) as fa:
        for chrom in A:
            archive=K/f"{chrom}.npz"
            if int(os.getenv("STRAND_COMPLETED","0"))>=int(chrom[3:]):
                with np.load(archive) as zz:
                    pos,n,counts=zz["pos"],zz["n"],zz["counts"]
                    for field in zz.files: assert zz[field].dtype.kind!="O"
                    assert n.sum()==len(pos)==len(counts)
                    for j,sample in enumerate(IDS):
                        depth=counts[:,j].sum(axis=2)
                        out.append(dict(sample=sample,chrom=chrom,windows=len(n),cg=len(pos),covered=(depth>0).sum(),
                                        plus=(depth[:,0]>0).sum(),minus=(depth[:,1]>0).sum(),
                                        both=(depth.min(1)>0).sum(),max_depth=depth.max()))
                print(chrom,"reused")
                continue
            source=Q/f'sequence/{chrom}.npz'
            tilesource=Q/f'acquisition/tiles/{chrom}.parquet'
            check(source,grid.loc[chrom].sha256)
            check(tilesource,tiles.loc[chrom].sha256)
            with np.load(source) as z:
                p=z['pos']
                idx=z['codes']
                off=z['shifted']
            names=['start','n','clean','wide','gc']+[f'total{i}' for i in [0,1,2,3,8,9,10,11]]
            x=pd.read_parquet(tilesource,columns=names,use_threads=False)
            assert (np.repeat(x.start.to_numpy(),x.n.to_numpy())==500*(p//500)).all()
            win=x.loc[x.clean&x.wide&(x.n>=5)].copy()
            hit=np.repeat((x.clean&x.wide&(x.n>=5)).to_numpy(),x.n.to_numpy())
            pos=p[hit]
            assert len(pos)==win.n.sum() and np.all(idx[hit]>=0)
            seq=fa.fetch(chrom).upper().encode()
            # Verify every extracted octamer, including strand and coordinate.
            ref=np.frombuffer(seq,dtype='S1')
            words=profile['words'].astype('S8').view('S1').reshape(-1,8)
            for j in range(8): assert np.all(ref[pos+j-3]==words[idx[hit],j])
            adult=np.column_stack([win[[f'total{i}',f'total{i+2}']].to_numpy(float).mean(1) for i in [9,8]])
            changes=[]
            for j,label in enumerate(labels):
                e=int(label[0])-1
                delta=adult[:,j//2]-win[[f'total{e}',f'total{e+2}']].to_numpy(float).mean(1)
                for key,flag in [('gain',delta>=20),('loss',delta<=-20)]:
                    given=called.loc[(called.chrom==chrom)&called[key+label],'start']
                    np.testing.assert_array_equal(np.sort(given),win.start.to_numpy()[flag])
                changes.append(delta)
            # Columns store counts of modified and unmodified Cs on plus and minus.
            counts=np.zeros((len(pos),4,2,2),np.int32)
            axis=(pos[:,None]+np.array([0,1])).ravel()
            assert np.all(np.diff(axis)>0)
            for j,sample in enumerate(IDS):
                with np.load(K/f'{chrom}.{sample}.npz') as c:
                    a=c['pos']
                    b=np.searchsorted(axis,a).clip(max=len(axis)-1)
                    ok=axis[b]==a
                    counts[b[ok]//2,j,b[ok]%2]=np.stack([c['m'][ok],c['u'][ok]],axis=1)
                depth=counts[:,j].sum(axis=2)
                out.append(dict(sample=sample,chrom=chrom,windows=len(win),cg=len(pos),covered=ok.sum(),
                                plus=(depth[:,0]>0).sum(),minus=(depth[:,1]>0).sum(),
                                both=(depth.min(1)>0).sum(),max_depth=depth.max()))
            assert counts.max()<65536
            np.savez_compressed(K/f'{chrom}.npz',pos=pos,code=idx[hit],off=off[hit],n=win.n,
                                repeat=win.start.isin(called.loc[(called.chrom==chrom)&(called.repeats_bp>0),'start']),gc=win.gc,adult=adult,change=np.column_stack(changes),
                                counts=counts.astype('u2'))
            print(chrom,'ok')
    z=pd.DataFrame(out)
    z.to_csv('results/counts.tsv',sep='\t',index=False)
    print(z.groupby('sample').sum(numeric_only=True))
if __name__=='__main__':
    print(sys.version,np.__version__,pd.__version__,pysam.__version__,pa.__version__)
    if os.getenv("STRAND_REUSE")!="1": pilot()
    combine()
