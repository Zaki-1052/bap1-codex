# investigations/em_strands/partners.py
"""Compare the observed EM phenotypes to two other studies on identical sites.

Cross-sex and cross-mouse products limit the inflation of raw squared
effects by measurement noise. Signed estimates and unstable ratios are
reported explicitly. WT and perturbed samples need not be paired animals.
"""
from sides import decode, raw_sets, matrix, TAB, PAIRS, np, pd, write, read, t
from shared import jack
from join import reference
from collections import defaultdict

ARMS=['gain','stable','loss','background','gain_KR','gain_Aclow','gain_neither_noac','loss_ac_loss']
CONTRASTS=['control','change']
GROUPS=['B_WT','B_mut','B_delta','other_WT','other_later','other_delta']
PAIRS_TO_SHOW=[(0,1),(0,2),(0,3),(0,5),(2,3),(2,4),(2,5),(3,4),(3,5)]
VECTORS=np.array([[1,0],[0,1],[-1,1]],float)


def proportions(a):
    b=a[...,0]
    n=a[...,1]
    return np.divide(100.*b,n,out=np.full(b.shape,np.nan),where=n>0),n


def selected(d,v,n):
    ref=reference()
    np.testing.assert_array_equal(ref['pos'],d.pos0)
    w,hw=proportions(ref['WGBS'])
    h,hh=proportions(ref['TAB'])
    li,hl=proportions(ref['Li39'])
    nano=ref['nano']
    nn=nano[...,:3].sum(-1)
    total=nano.reshape(len(v),2,2,2,-1).sum(2)
    nm=total[...,:3].sum(-1)
    nc=total[...,:2].sum(-1)
    nt=np.divide(100.*nc,nm,out=np.full(nm.shape,np.nan),where=nm>0)
    nh=np.divide(100.*total[:,:,:,0],nm,out=np.full(nm.shape,np.nan),where=nm>0)
    base=(n.min((1,2))>=3)&ref['same_mm9']
    other=np.minimum(hw.min((1,2)),hl.min((1,2)))
    common=base&(other>0)
    deeper=base&(other>=3)
    for name,sel in [('standard',common),('deep',deeper)]:
        yield name,sel,dict(He=w,Li=li)
    # Assay-specific observations are on the same sites only in this restriction.
    both=common&(hh.min((1,2))>0)&(nn.min((1,2))>=5)
    yield 'chemistry',both,dict(He=w,Li=li,He_H=h,He_T_minus_H=w-h,nano=nt,nano_H=nh,nano_M=nt-nh)


def arrays(ch,x,code,y,mode):
    # Chromosome-level Gram matrices for the 4 EM and 2 or 4 external
    # measurements, retaining a full set of omission calculations.
    z=np.column_stack([x,y])
    edges=ch.searchsorted(np.arange(1,21))
    g=jack(np.stack([z[l:r].T@z[l:r] for l,r in zip(edges[:-1],edges[1:])]))
    s=x.shape[1]
    n=g[:,0,0]
    means=g[:,0,s:]/n[:,None]
    a=g[:,s:,s:]/n[:,None,None]
    average=means[:,:,None]*means[:,None,:]
    xx=g[:,:s,:s]
    xy=g[:,:s,s:]
    assert np.linalg.cond(xx).max()<1.e4
    fit=np.linalg.solve(xx,xy)
    prediction=(xy.transpose(0,2,1)@fit)/n[:,None,None]
    yield 'uncentered',a,means
    yield 'centered',a-average,means
    yield 'score',prediction-average,means
    yield 'after_score',a-prediction,means
    if mode=='primary':
        ix=(ch-1)*4096+code
        q=np.column_stack([np.bincount(ix,weights=k,minlength=19*4096)
                           for k in [np.ones(len(y)),*y.T]]).reshape(19,4096,-1)
        m=jack(q)
        matrix=np.divide(m[:,:,1:],np.sqrt(m[:,:,:1]),out=np.zeros_like(m[:,:,1:]),where=m[:,:,:1]>0)
        motif=matrix.transpose(0,2,1)@matrix/n[:,None,None]
        yield 'motif',motif-average,means
        yield 'after_motif',a-motif,means


def project(g,raw):
    # Define the latent second moments of [control, mutant] using M1-F1
    # cross-products within the EM evaluation batch (or their M2-F2 peers).
    # Different mice/pools never supply both factors of a replicate covariance.
    # Use all cross combinations between the two studies.
    assert g.shape[-1] in (6,8)
    n=3 if g.shape[-1]==6 else 4
    a=np.zeros((20,n,n))
    weight=np.zeros((n,g.shape[-1]))
    weight[0,[0,2]]=.5
    weight[1,[1,3]]=.5
    weight[2,4:6]=.5
    if n==4:weight[3,6:8]=.5
    a[:]=weight@g@weight.T
    if not raw:
        a[:,0,0]=g[:,0,2]
        a[:,1,1]=g[:,1,3]
        a[:,0,1]=a[:,1,0]=(g[:,0,3]+g[:,2,1])/2
        a[:,2,2]=g[:,4,5]
        if n==4:a[:,3,3]=g[:,6,7]
    full=np.zeros((n+2 if n==4 else 4,n))
    full[:3,:2]=VECTORS
    full[3:,2:]=VECTORS if n==4 else np.array([[1.]])
    return full@a@full.T,full@weight


def collect(d,v,n):
    x=matrix(d)
    raw=[];observations=[];arrays_by=defaultdict(list);labels=[]
    chrom=d.chrom.str[3:].astype('i8').values
    code=d.code.to_numpy('i8')
    for subset,ok,sets in selected(d,v,n):
        for screen in ['11','12','21','22']:
            group=raw_sets(d,screen)
            j=2-int(screen[1])
            assert PAIRS[j][1]==str(j+1) and PAIRS[j+2][1]==str(j+1)
            order=[j,j+4,j+2,j+6]
            for name in ARMS:
                if subset!='standard' and name not in ['gain','loss','stable','gain_KR','gain_Aclow']:continue
                sel=np.flatnonzero(ok&group[name])
                assert len(sel)>=200
                for other,h in sets.items():
                    y=np.column_stack([v[sel][:,order],h[sel]])
                    assert y.shape[2]==2 and np.isfinite(y).all()
                    for signal,values in [('orientation',y[:,:,0]-y[:,:,1]),('level',y.mean(2))]:
                        info=dict(source=other,coverage=subset,signal=signal,group=name)
                        detail='primary' if subset=='standard' and name in ['gain','loss','stable'] else 'reduced'
                        for model,g,means in arrays(chrom[sel],x[sel],code[sel],values,detail):
                            if subset!='standard' and model not in ['centered','uncentered','after_score']:continue
                            if model=='uncentered':
                                a,m=project(g,True)
                                v0=m@means[0]
                                observations.append(dict(**info,screen=screen,batch=j+1,n=len(sel),
                                                       **dict(zip(GROUPS,v0))))
                            for form in ['observed','crossed']:
                                a,m=project(g,form=='observed')
                                key=(other,subset,signal,name,model,form)
                                arrays_by[key].append(a)
                                raw.append(dict(**info,screen=screen,model=model,form=form,n=len(sel),row=len(labels)))
                                full=np.full((20,6,6),np.nan)
                                full[:,:a.shape[1],:a.shape[2]]=a
                                labels.append(full)
            print(subset,screen,len(raw),flush=True)
    write(pd.DataFrame(observations),TAB/'partners_means.tsv.gz',float_format='%.12g')
    write(pd.DataFrame(raw),TAB/'partners_index.tsv.gz')
    np.savez_compressed(TAB/'partners.npz',gram=np.stack(labels),terms=GROUPS)
    return arrays_by


def report(data):
    records=[];flags=[]
    for key,measurements in data.items():
        info=dict(zip(['source','coverage','signal','group','model','form'],key))
        assert len(measurements)==4
        joint=np.stack(measurements)
        arr=joint.mean(0)
        np.testing.assert_allclose(arr,arr.transpose(0,2,1),atol=1.e-7)
        def add(identifier,h):
            for k,z in h.items():
                assert np.isfinite(z).all()
                w=t.ppf(.975,18)*np.sqrt(18)*np.std(z[1:])
                records.append(dict(**info,**identifier,quantity=k,value=z[0],lo=z[0]-w,hi=z[0]+w))
        for a,b in PAIRS_TO_SHOW:
            if b>=arr.shape[-1]:continue
            label=dict(x=GROUPS[a],y=GROUPS[b])
            for adjust in (['none','B_WT','own_WT','both_WT'] if (a,b)==(2,5) else ['none']):
                meta=dict(**label,adjust=adjust)
                xa=arr[:,a,a];yb=arr[:,b,b];dot=arr[:,a,b]
                if adjust!='none':
                    if adjust=='own_WT':
                        # Remove from each change its projection on the untreated
                        # profile in the same experiment. Includes their overlap.
                        if np.min(arr[:,0,0])<=0 or np.min(arr[:,3,3])<=0:
                            flags.append(dict(**info,**meta,reason='nonpositive control second moment'))
                            continue
                        ax=arr[:,0,a]/arr[:,0,0];by=arr[:,3,b]/arr[:,3,3]
                        dot=dot-ax*arr[:,0,b]-by*arr[:,3,a]+ax*by*arr[:,0,3]
                        xa=xa-ax*arr[:,0,a]
                        yb=yb-by*arr[:,3,b]
                    else:
                        j=[0] if adjust=='B_WT' else [0,3]
                        base=arr[:,j][:,:,j]
                        if np.linalg.eigvalsh(base).min()<=1.e-9:
                            flags.append(dict(**info,**meta,reason='nonpositive baseline moment matrix'))
                            continue
                        left=arr[:,j][:,:,[a,b]]
                        out=left.transpose(0,2,1)@np.linalg.solve(base,left)
                        dot=dot-out[:,0,1];xa=xa-out[:,0,0];yb=yb-out[:,1,1]
                h=dict(x2=xa,y2=yb,xy=dot)
                if xa.min()>0:h['y_on_x']=dot/xa
                if yb.min()>0:
                    h['x_on_y']=dot/yb
                    h['residual_x2']=xa-dot**2/yb
                if min(xa.min(),yb.min())>0:
                    h['similarity']=dot/np.sqrt(xa*yb)
                    if np.max(abs(h['similarity']))>1:
                        flags.append(dict(**info,**meta,reason='absolute similarity above one in estimate or omission'))
                else:flags.append(dict(**info,**meta,reason='nonpositive norm, selected ratios unavailable'))
                add(meta,h)
    write(pd.DataFrame(flags),TAB/'partners_flags.tsv.gz')
    out=pd.DataFrame(records)
    write(out,TAB/'partners.tsv.gz',float_format='%.12g')
    q=out.query("x=='B_delta' and y=='other_delta' and coverage=='standard' and form=='crossed' and "
            "group in ['gain','loss','gain_KR','gain_Aclow'] and model in ['centered','after_score','after_motif'] and "
            "adjust in ['none','own_WT'] and quantity in ['x2','y2','xy','similarity','x_on_y']")
    print(q.pivot(index=['source','signal','group','model','adjust'],columns='quantity',values='value').round(3).to_string())


def check():
    # Independent reconstruction on simulated matched samples with a
    # deliberately nonrandom set of flanks, including refitting on omissions.
    rng=np.random.default_rng(10204)
    m=19380
    design=np.column_stack([np.ones(m),rng.normal(size=(m,6))])
    word=rng.integers(0,4096,m)
    signal=rng.normal(size=(m,8))+design[:,1:]@rng.normal(size=(6,8))
    chrom=np.repeat(np.arange(1,20),m//19)
    for label,gram,means in arrays(chrom,design,word,signal,'primary'):
        ref,_=project(gram,False)
        for k in [0,3,19]:
            use=chrom!=k
            y=signal[use];x=design[use]
            predicted=x@np.linalg.lstsq(x,y,rcond=None)[0]
            cell=pd.DataFrame(y).groupby(word[use]).transform('mean').to_numpy()
            v={'uncentered':y,'centered':y-y.mean(0),'score':predicted-y.mean(0),'after_score':y-predicted,
               'motif':cell-y.mean(0),'after_motif':y-cell}[label]
            left=v[:,1]-v[:,0];right=v[:,3]-v[:,2]
            a=v[:,6:].mean(1)-v[:,4:6].mean(1)
            np.testing.assert_allclose(ref[k,2,2],np.mean(left*right),atol=1.e-9)
            np.testing.assert_allclose(ref[k,2,5],np.mean(.5*(left+right)*a),atol=1.e-9)
            tr=np.mean(v[:,6]*v[:,7]+v[:,4]*v[:,5]-2*v[:,4:6].mean(1)*v[:,6:].mean(1))
            np.testing.assert_allclose(ref[k,5,5],tr,atol=1.e-9)
    print('cross-product and fitting identities verified')


if __name__=='__main__':
    check()
    panel,levels,coverage,reported=decode()
    report(collect(panel,levels,coverage))
