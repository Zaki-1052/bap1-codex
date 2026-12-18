# investigations/architecture/code/verify_range.py
"""Remeasure regional distance ratios and partner scores from 100 kb Coolers."""
from maturation import *
import h5py
import time

def validate(lib,d,b,ref):
    fn=Path(os.environ['LAB_RS'])/'hic/cool/cooltools/mark_saddle/dev_comparison/data/replicate_validation/coolers/100kb'/lib.split('_')[0]/(lib.split('_',1)[1]+'.100kb.cool')
    with h5py.File(fn) as f:
        names=f['chroms/name'].asstr()[:]
        chrom=f['bins/chrom'][:]
        start=f['bins/start'][:]
        sz=len(start)
        assert f.attrs['bin-size']==100000
        mb=np.array([IX[c,int(round((s+50000)/SIZE))*SIZE] if c!='chrM' else N for c,s in zip(names[chrom],start)],'i')
        auto=np.isin(names[chrom],AUTOS)
        valid=pd.MultiIndex.from_arrays([names[chrom],start//100000]).isin(ref)
        weights=f['bins/weight'][:]
        fullok=np.isin(mb,d.index)
        nums=np.zeros((N+1,4))
        cols=np.append(CPG*1.e6,np.nan)
        for k in range(0,f.attrs['nnz'],3000000):
            block=slice(k,k+3000000)
            p,q=f['pixels/bin1_id'][block],f['pixels/bin2_id'][block]
            read=f['pixels/count'][block]
            p=p.astype('i');q=q.astype('i')
            for i,j in [(p,q),(q,p)]:
                a=mb[i];r=mb[j]
                keep=fullok[i]&(r!=a)&np.isfinite(cols[r])
                nums[:,0]+=np.bincount(a[keep],weights=read[keep],minlength=N+1)
                nums[:,1]+=np.bincount(a[keep],weights=read[keep]*cols[r[keep]],minlength=N+1)
                keep=(chrom[i]==chrom[j])&fullok[i]&fullok[j]&(r!=a)
                for col,sel in enumerate([keep&(np.abs(r-a)<10),keep&(np.abs(r-a)>=10)]):
                    nums[:,col+2]+=np.bincount(a[sel],weights=read[sel],minlength=N+1)
        rows=nums[d.index]
        errs=[]
        for key,res in [('raw_color',rows[:,1]/rows[:,0]),('raw_w_ultra',rows[:,3]/rows[:,2])]:
            libidx=LIB.index(lib)
            est=b[key][:,libidx]
            if key=='raw_w_ultra':est=est/b['raw_w_near'][:,libidx]
            err=np.abs(est-res).max()
            np.testing.assert_allclose(est,res,rtol=5e-9)
            errs.append(err)
        # Use exact sparse row boundaries to read only cis cells and build
        # offset-specific observed and expected counts within each chromosome.
        counts=np.zeros((N+1,4,3))
        chromoff=f['indexes/chrom_offset'][:]
        rowstart=f['indexes/bin1_offset'][:]
        for h,c in enumerate(names):
            if c not in AUTOS:continue
            lo,hi=chromoff[h:h+2].astype(int)
            sl=slice(rowstart[lo],rowstart[hi])
            q=f['pixels/bin2_id'][sl].astype(int)
            ok=q<hi
            p=f['pixels/bin1_id'][sl][ok].astype(int)
            v=f['pixels/count'][sl][ok].astype(float)
            q=q[ok]
            n=hi-lo
            assert (start[lo:hi]==np.arange(n)*100000).all()
            u=np.triu_indices(n,1)
            for ver in range(4):
                plain=ver==0
                y=np.ones(n,bool) if plain else valid[lo:hi]
                fit=np.ones(n) if ver<2 else weights[lo:hi]
                use=y[p-lo]&y[q-lo]&(p!=q)
                left=p[use];right=q[use];delta=right-left
                obs=v[use]*fit[left-lo]*fit[right-lo]
                if ver==3:
                    avail=y[u[0]]&y[u[1]]
                    possible=np.bincount(u[1][avail]-u[0][avail],minlength=n)
                    total=np.bincount(delta,weights=obs,minlength=n)
                    assert (possible[delta]>0).all() and (total[delta]>0).all()
                    obs=obs*possible[delta]/total[delta]
                for i,sel in enumerate([(delta>=10)&(delta<100),(delta>=100),(delta>0)&(delta<10)]):
                    for side in (left,right):
                        counts[:,ver,i]+=np.bincount(mb[side[sel]],weights=obs[sel],minlength=N+1)
        y=counts[d.index]
        assert np.isfinite(y).all() and y.min()>0
        return y,errs
def run():
    d,b=load()
    ref=pd.MultiIndex.from_frame(pd.read_csv(CR/'trans_reference.tsv.gz',sep='\t',usecols=['chrom','b100']))
    v=[];errors=[]
    for lib in LIB:
        path=T/(lib+'_verify.npz')
        if path.exists():
            with np.load(path) as z0:
                v.append(z0['y'])
                errors.append([lib,*z0['err']])
            print('cached',lib)
            continue
        ts=time.time()
        y,err=validate(lib,d,b,ref)
        np.savez(path,y=y,err=err)
        v.append(y);errors.append([lib,*err])
        print(lib,round(time.time()-ts,1),err)
    write(pd.DataFrame(errors,columns=['library','max_error_color','max_error_ratio']),'recheck.tsv')
    matched=read('matched.tsv.gz').query("form=='mid'")
    out=[];vals=[]
    for j,label in enumerate(['all','clean','balanced','balancedOE']):
        for k,name in [(0,'u10_near'),(2,'u10_subMb')]:
            num=np.stack(v,axis=-1)[:,j,1,:]
            den=np.stack(v,axis=-1)[:,j,k,:]
            m=pd.DataFrame(np.log2(num/den),index=d.index,columns=LIB)
            tab=(m.loc[matched.gain_idx].to_numpy()-m.loc[matched.loss_idx].to_numpy())
            ans=tab.mean(axis=0)
            vals.append(dict(scheme=label,metric=name,**dict(zip(LIB,ans))))
            for key,c in CON.items():
                out.append(dict(scheme=label,metric=name,contrast=key,**welch(np.split(ans,4),c)))
            write(m.reset_index(),'fine_'+label+'_'+name+'.tsv.gz')
    write(pd.DataFrame(out),'fine_effects.tsv')
    write(pd.DataFrame(vals),'fine_projections.tsv')
if __name__=='__main__':run()
