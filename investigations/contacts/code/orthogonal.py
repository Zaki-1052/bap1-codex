# investigations/contacts/code/orthogonal.py
"""Obtain site-matched pilot contrasts without treating reads as biological replicates."""
from common import *
from multi25 import CORE,RR
from raw_maps import chromsizes
from itertools import product
import h5py
import pyarrow as pa

pa.set_cpu_count(1);pa.set_io_thread_count(1)
PILOTS=['ctrl_3139','ctrl_3200','mut_3201','mut_3391']
PAIRLIST=[(i,j,f'{PILOTS[i]}-{PILOTS[j]}') for i,j in product(range(2),range(2,4))]
MASKS={'CA':[0,1,2,3],'CAC':[1],'CC':[4,5,6,7],'CT':[12,13,14,15],
       'CTC':[13],'CAA':[0],'CAG':[2],'CAT':[3]}

def cpg(chrom,n):
    with np.load(CORE/'wgbs'/f'{chrom}.npz') as w:
        pos=w['pos'];counts=w['counts']; assert w['samples'].tolist()==PILOTS
    with np.load(CORE/'cg'/f'{chrom}.npz') as c:
        np.testing.assert_equal(pos,c['pos'])
        rates=c['rates']; ids=c['sample_id'].astype(str)
    assert counts.shape==(len(pos),4,2)
    depth=counts.sum(axis=2)
    ok=(depth>0)&(depth<=20)
    supported=np.all(rates>=0,axis=(1,2))
    evc=np.flatnonzero(np.char.startswith(ids,'evoC-Bap1-ctrl'))
    evm=np.flatnonzero(np.char.startswith(ids,'evoC-Bap1-mut'))
    assert len(evc)==len(evm)==4
    evdiff=(rates[:,evm,:].sum(axis=2).mean(axis=1)-rates[:,evc,:].sum(axis=2).mean(axis=1))/1000
    meth=np.divide(counts[:,:,0],depth,out=np.full(depth.shape,np.nan),where=ok)
    result={}
    def summarize(wh,mask,diff):
        sel=supported&mask
        posbin=pos[sel]//25000
        z=np.bincount(posbin,minlength=n)
        result[f'wgc_n_{wh}']=z
        for assay,measure in [('wgc',diff),('evc',evdiff)]:
            y=np.bincount(posbin,weights=measure[sel],minlength=n)
            result[f'{assay}_delta_{wh}']=np.divide(100*y,z,out=np.full(n,np.nan),where=z>0)
    for i,j,pair in PAIRLIST:
        summarize(pair,ok[:,i]&ok[:,j],meth[:,j]-meth[:,i])
    mu=np.nansum(meth[:,2:],axis=1)/np.maximum(1,ok[:,2:].sum(axis=1))
    co=np.nansum(meth[:,:2],axis=1)/np.maximum(1,ok[:,:2].sum(axis=1))
    summarize('pool',ok[:,:2].any(axis=1)&ok[:,2:].any(axis=1),mu-co)
    summarize('common',ok.all(axis=1),mu-co)
    return result

def noncg(chrom,n):
    result={}
    with h5py.File(CORE/'noncg/pilot'/f'{chrom}.h5','r') as f:
        assert f.attrs['chromosome']==chrom and f.attrs['contexts'].tolist()[:4]==['CAA','CAC','CAG','CAT']
        for method in ['emseq','wgbs']:
            data=[]
            for sample in PILOTS:
                x=f[f'{method}_{sample}']
                p=x['p'][:]; c=x['c'][:]; v=x['v'][:]
                assert np.all(p[1:]>p[:-1]) and np.all(np.isfinite(v))
                assert np.all((0<=v)&(v<=1))
                assert len(p)==x.attrs['n_obs']
                data.append((p,c,v))
            for i,j,pair in PAIRLIST:
                a,c,u=data[i]; b,e,v=data[j]
                # All positions are strictly sorted. Keep exactly those supplied by both assays
                # for this pair of libraries, comparing the same sequence context and strand.
                z=np.minimum(np.searchsorted(b,a),len(b)-1)
                keep=(b[z]==a)&(c<16)
                m=z[keep]
                assert (c[keep]==e[m]).all()
                k=a[keep]//25000
                code=c[keep]
                diff=v[m]-u[keep]
                index=k*16+code
                wide_n=np.bincount(index,minlength=16*n).reshape(n,16)
                wide_delta=np.bincount(index,weights=diff,minlength=16*n).reshape(n,16)
                for tag,loc in MASKS.items():
                    count=wide_n[:,loc].sum(axis=1)
                    effect=wide_delta[:,loc].sum(axis=1)
                    result[f'{method}_{tag}_n_{pair}']=count
                    result[f'{method}_{tag}_delta_{pair}']=np.divide(
                        100*effect,count,out=np.full(n,np.nan),where=count>0)
                if chrom=='chr19' and i==0 and j==2:
                    # Independent set intersection in one chromosome.
                    common,ii,jj=np.intersect1d(a,b,assume_unique=True,return_indices=True)
                    for tag in ['CAC','CA','CC']:
                        good=np.isin(c[ii],MASKS[tag])
                        np.testing.assert_allclose(result[f'{method}_{tag}_n_{pair}'].sum(),good.sum())
                        delta=(v[jj[good]]-u[ii[good]]).mean(dtype=np.float64)
                        test=np.nansum(result[f'{method}_{tag}_delta_{pair}']*result[f'{method}_{tag}_n_{pair}'])/good.sum()
                        np.testing.assert_allclose(100*delta,test,atol=1e-7)
    return result

def main():
    info(); regions=[]
    inputs=[RR/'code/core/pack_wgbs.py',RR/'results/core/wgbs_samples.tsv',
            ROOT.parent/'noncg/code/pilot_extract.py',ROOT.parent/'noncg/records/pilot_extract_lexical_error.py']
    for chrom,size in chromsizes().items():
        n=(size+24999)//25000
        table=pd.DataFrame({'chrom':chrom,'start':np.arange(n)*25000,**cpg(chrom,n),**noncg(chrom,n)})
        inputs.extend([CORE/'noncg/pilot'/f'{chrom}.h5',CORE/'wgbs'/f'{chrom}.npz'])
        print(chrom,len(table),'CpGs',table.wgc_n_pool.sum(),'all four',table.wgc_n_common.sum())
        regions.append(table)
    d=pd.concat(regions,ignore_index=True)
    d.to_parquet(CACHE/'pilot25.parquet',index=False)
    file_index(inputs,'pilot_files.tsv')
if __name__=='__main__': main()
