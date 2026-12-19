# investigations/em_strands/shared.py
"""Quantify strand differences shared between independent male and female pools.

Products of separate measurements preserve signed biological variation
shared across the pools. This calculation does not infer the variance of
individual cells, or separate common technical errors from shared biology.
"""
from sides import raw_sets, decode, SPLITS, matrix, PAIRS, TAB, read, write, np, pd, t, basis
from collections import defaultdict

BASE=['gain','stable','loss','background','gain_KR','gain_Aclow','gain_neither_noac','gain_remainder','loss_ac_loss']
METRICS=['C','M','shared','delta','delta_on_C','delta_on_M','M_minus_C','change_mean']
XT=['A','B','TM','D1','shift_A','shift_TM']
STAT=['rms_C','rms_M','rms_ratio','rms_delta','correlation','mutant_on_control','drop_in_norm','delta_frac_ctr']
SETTINGS={'primary':3,'every1':1,'every5':5}


def jack(values):
    a=values.sum(0,keepdims=True)
    return np.concatenate([a,a-values])


def blocksum(values,chrom):
    counts=np.bincount(chrom,minlength=20)[1:]
    assert counts.sum()==len(values) and (np.diff(chrom)>=0).all()
    assert counts.min()>0
    return np.add.reduceat(values,np.r_[0,counts.cumsum()[:-1]],axis=0)


def genomic_terms(x,y,c):
    # y columns are male control and mutant, female control and mutant.
    # Return all cross-products plus projections onto selected sequences.
    z=np.column_stack([x,y])
    by=np.zeros((19,z.shape[1],z.shape[1]))
    for i,(a,b) in enumerate(zip(c.searchsorted(np.arange(1,20)),c.searchsorted(np.arange(2,21)))):
        by[i]=z[a:b].T@z[a:b]
    stats=jack(by)
    n=stats[:,0,0]
    h=stats[:,-4:,-4:]
    sums=stats[:,-4:,0]
    mean=sums/n[:,None]
    overall=mean[:,:,None]*mean[:,None,:]*n[:,None,None]
    def project(ix):
        xx=stats[:,ix][:,:,ix]
        xy=stats[:,ix,-4:]
        if np.linalg.cond(xx).max()>=1.e4:raise ArithmeticError('weak fits')
        b=np.linalg.solve(xx,xy)
        return xy.transpose(0,2,1)@b
    values={'raw':h,'centered':h-overall,'intercept':overall}
    for name,ix in [('scores',[0,1,2,3,4]),('shifted',[0,5,6]),('A',[0,1]),('adjusted',list(range(7)))]:
        comp=project(ix)
        values[name]=comp-overall
        values['after_'+name]=h-comp
    for j,name in enumerate(XT,1):
        values['unique_'+name]=values['adjusted']-(project([k for k in range(7) if k!=j])-overall)
    return values,n


def motif_terms(y,c,code):
    # Exact written 8-mer in reference orientation. Both strands of a
    # CpG are kept together. Orientations of a reverse complement are
    # deliberately distinct in this most flexible technical adjustment.
    ix=(c-1)*4096+code
    arr=np.stack([np.bincount(ix,weights=u,minlength=19*4096) for u in [np.ones(len(y)),*y.T]],1)
    z=jack(arr.reshape(19,4096,-1))
    count=z[:,:,0]
    use=np.divide(z[:,:,1:],np.sqrt(count[:,:,None]),out=np.zeros_like(z[:,:,1:]),where=count[:,:,None]>0)
    return use.transpose(0,2,1)@use,(count>0).sum(1)


def terms(matrix,n):
    a=matrix/n[:,None,None]
    ctrl=a[:,0,2]
    mut=a[:,1,3]
    shared=(a[:,1,2]+a[:,0,3])/2
    delta=ctrl+mut-2*shared
    return np.column_stack([ctrl,mut,shared,delta,shared-ctrl,mut-shared,mut-ctrl,(ctrl+mut)/2])


def biological(v,depth,j):
    # Use two non-overlapping sex pairs in a batch. No sex appears on
    # both sides of a variance or covariance calculation.
    order=[j,j+4,j+2,j+6]
    s=v[:,order]
    n=depth[:,order]
    assert np.isfinite(s).all() and n.min()>0
    yield 'T_minus',s[:,:,0]-s[:,:,1]
    yield 'T_mean',s.mean(2)
    yield 'log2_depth',np.log2(n[:,:,0]/n[:,:,1])


def verify(x,y,c,word,values,n):
    df=pd.DataFrame(y)
    raw=df.groupby(word,sort=False).transform('mean').values
    fit=x@np.linalg.lstsq(x,y,rcond=None)[0]
    for name,z in [('raw',y),('motif',raw-y.mean(0)),('after_motif',y-raw),('after_adjusted',y-fit)]:
        q=terms(values[name],n)
        np.testing.assert_allclose((z[:,0]*z[:,2]).mean(),q[0,0],atol=1e-7)
        np.testing.assert_allclose((z[:,1]*z[:,3]).mean(),q[0,1],atol=1e-7)
        np.testing.assert_allclose(((z[:,1]-z[:,0])*(z[:,3]-z[:,2])).mean(),q[0,3],atol=1e-7)
        direct=terms(np.stack([z[c!=k].T@z[c!=k] for k in [3,18]]),n[[3,18]])
        if name=='raw':np.testing.assert_allclose(direct,q[[3,18]],atol=1e-6)
    print('checked group means, direct products, residuals, two omissions.')


def evaluate(d,v,n):
    by=defaultdict(list);rows=[];support=[];basis_out=[]
    x=matrix(d)
    chrom=d.chrom.str[3:].astype('i8').to_numpy()
    first=basis.basis()
    for setting,minimum in SETTINGS.items():
        ok=n.min((1,2))>=minimum
        for screen in SPLITS:
            batch=3-int(screen[1])
            use=raw_sets(d,screen)
            for group in BASE:
                if setting!='primary' and group not in ['gain','stable','loss']:continue
                subset=np.flatnonzero(use[group]&ok)
                design=x[subset]
                ch=chrom[subset]
                code=d.code.to_numpy()[subset].astype('i8')
                summary=dict(screen=screen,batch=batch,group=group,coverage=setting)
                assert len(subset)>100 and np.diff(ch).min()==0
                for name,y in biological(v[subset],n[subset],batch-1):
                    st,total=genomic_terms(design,y,ch)
                    motif,freq=motif_terms(y,ch,code)
                    st['motif']=motif-st['intercept']
                    st['after_motif']=st['raw']-motif
                    if group=='gain' and screen=='11' and setting=='primary':verify(design,y,ch,code,st,total)
                    if name=='T_minus':
                        support.append(dict(**summary,sites=len(subset),words=int(freq[0]),eligible=int(use[group].sum())))
                        # A projection onto additive sequence and residual separately.
                        # The uniform 4096-word basis is the same as in flank_basis.py.
                        for model,x0 in first.items():
                            raw=x0[code]
                            mat=np.column_stack([raw,y])
                            cut=ch.searchsorted(np.arange(1,21))
                            gram=jack(np.stack([mat[l:r].T@mat[l:r] for l,r in zip(cut[:-1],cut[1:])]))
                            est=np.linalg.solve(gram[:,:-4,:-4],gram[:,:-4,-4:])
                            if model=='partition':
                                focus={'additive':est[:,-2,:],'residual':est[:,-1,:],
                                       'additive_minus_residual':est[:,-2,:]-est[:,-1,:]}
                            else:
                                focus={'A' if model=='original' else 'A_after_bases':est[:,1,:]}
                            for term,b in focus.items():
                                ct=.5*(b[:,0]+b[:,2]);mt=.5*(b[:,1]+b[:,3])
                                for effect,z in [('control',ct),('mutant',mt),('difference',mt-ct)]:
                                    basis_out.append(dict(**summary,term=term,effect=effect,estimate=z[0],
                                         M=b[0,0] if effect=='control' else b[0,1] if effect=='mutant' else b[0,1]-b[0,0],
                                         F=b[0,2] if effect=='control' else b[0,3] if effect=='mutant' else b[0,3]-b[0,2],
                                         **dict(zip(['omit'+str(i) for i in range(1,20)],z[1:]))))
                    for part,gram in st.items():
                        a=terms(gram,total)
                        rows.append(dict(**summary,response=name,component=part,**dict(zip(METRICS,a[0]))))
                        by[group,setting,name,part].append(a)
            print(setting,screen,len(rows),flush=True)
    return by,rows,support,basis_out


def derive(m):
    ctrl,mut,cross,d,dc,dm,change,both=m.T
    assert np.allclose(d,dm-dc,atol=1.e-9)
    out=dict(zip(METRICS,m.T))
    # Omit unstable ratios if any input denominator is nonpositive.
    if ctrl.min()>0:out['rms_C']=np.sqrt(ctrl)
    if mut.min()>0:out['rms_M']=np.sqrt(mut)
    if d.min()>0:out['rms_delta']=np.sqrt(d)
    if min(ctrl.min(),mut.min())>0:
        out['rms_ratio']=np.sqrt(mut/ctrl)
        out['correlation']=cross/np.sqrt(ctrl*mut)
        out['drop_in_norm']=np.sqrt(ctrl)-np.sqrt(mut)
    if ctrl.min()>0:
        out['mutant_on_control']=cross/ctrl
        out['delta_frac_ctr']=d/ctrl
    return out


def summary(by):
    out=[];flags=[]
    for (grp,setting,key,part),lst in by.items():
        assert len(lst)==4
        m=np.stack(lst)
        combined=m.mean(0)
        info=dict(group=grp,coverage=setting,response=key,component=part)
        v=derive(combined)
        estimates=[derive(m[[1,3]].mean(0)),derive(m[[0,2]].mean(0))]
        for label,b in v.items():
            width=t.ppf(.975,18)*np.std(b[1:])*np.sqrt(18)
            obs=[]
            for h in estimates:obs.append(h[label][0] if label in h else np.nan)
            out.append(dict(**info,measure=label,value=b[0],lo=b[0]-width,hi=b[0]+width,batch1=obs[0],batch2=obs[1]))
        if set(STAT)-set(v):flags.append(dict(**info,undefined=','.join(sorted(set(STAT)-set(v)))))
    write(pd.DataFrame(flags),TAB/'shared_unavailable.tsv')
    z=pd.DataFrame(out)
    write(z,TAB/'shared.tsv.gz',float_format='%.12g')
    f=z.query("response=='T_minus' and coverage=='primary' and component in ['raw','centered','scores','after_scores','motif','after_motif']")
    print(f.pivot(index=['group','component'],columns='measure',values='value').round(3).to_string())


def main():
    by,rows,support,raw=evaluate(*decode()[:3])
    write(pd.DataFrame(rows),TAB/'shared_screens.tsv.gz',float_format='%.12g')
    write(pd.DataFrame(support),TAB/'shared_support.tsv')
    a=pd.DataFrame(raw)
    write(a,TAB/'component_splits.tsv.gz',float_format='%.12g')
    q=[]
    for key,c in a.groupby(['group','coverage','term','effect']):
        assert len(c)==4
        x=c[['estimate',*['omit'+str(i) for i in range(1,20)]]].mean().values
        h=t.ppf(.975,18)*np.std(x[1:])*np.sqrt(18)
        z=c.groupby('batch')[['M','F']].mean().values.ravel()
        np.testing.assert_allclose(z.mean(),x[0])
        w=t.ppf(.975,3)*np.std(z,ddof=1)/2
        q.append(dict(zip(['group','coverage','term','effect'],key))|
                  dict(value=x[0],lo=x[0]-h,hi=x[0]+h,pool_lo=x[0]-w,pool_hi=x[0]+w,
                       **dict(zip(['M1','F1','M2','F2'],z))))
    write(pd.DataFrame(q),TAB/'components.tsv')
    summary(by)


if __name__=='__main__':main()
