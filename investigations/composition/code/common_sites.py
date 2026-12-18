# investigations/composition/code/common_sites.py
"""Paired controls for reference sparsity. No imputation or platform calibration on these dyads."""
from mixtures import *
from scipy.sparse import diags
from scipy.stats import t as student

def subsets():
    yield 'all12',NAMES,None
    yield 'six',MAJOR,None
    for h in [0,1]:yield 'six_half'+str(h),MAJOR,h
    yield 'nine',NAMES[:9],None

def exact(ref,names,h):
    measured=np.ones(len(ref),bool)
    a=np.empty((len(ref),len(names)),np.float32)
    for j,name in enumerate(names):
        m,n=get_counts(name,h).T
        measured&=n>0
        np.divide(100.*m,n,where=n>0,out=a[:,j])
    a[~measured]=0.
    assert np.isfinite(a).all()
    print("strict support",names,h,int(measured.sum()),flush=True)
    return measured,a

def condition(mat,keep):
    small=mat.copy()
    small.data*=keep[small.indices]
    small.eliminate_zeros()
    n=np.diff(small.indptr)
    assert n.max()>0
    small.data=1./np.repeat(n,n)
    assert np.allclose(np.asarray(small.sum(axis=1)).flatten(),(n>0).astype(int))
    return small,n

def paired(ref,sets,support):
    for name,s in sets.items():
        core,flank=focal(ref,s)
        c,nc=condition(core,support)
        f,nf=condition(flank,support)
        k=(nc>0)&(nf>0)
        if k.sum()==0:raise RuntimeError((name,"empty common subset"))
        for tag,mat in [('core',c),('flank',f)]:
            yield pool(name+'_'+tag,mat[k])
    # At regional scale, each bin with support gets equal weight.
    p=read(AX/'axis25_minimal.tsv.gz')
    for name in BINS:
        u=int(name[1]);a=int(name[-1])
        g=p.loc[(p.uq==u)&(p.pq==a)]
        b=key(g.chrom,g.start)
        v,n=condition(windows(ref,b,b+25000,expected=g.ncg.to_numpy()),support)
        yield pool(name,v[n>0])

def create():
    ref=get_grid()
    sets={k:s for k,s in assay_sets() if k+"_core" in CORE+FRANK}
    assert len(sets)==4
    stages=[]
    for tag,names,h in subsets():
        support,p=exact(ref,names,h)
        meta,mats=zip(*paired(ref,sets,support))
        meta=pd.DataFrame(meta)
        mat=vstack(mats,format='csr')
        values=mat@p
        assert values.shape==(len(meta),len(names)) and (values>0).all() and (values<100).all()
        save_npz(DEST/f"{tag}.npz",mat)
        for j,k in enumerate(names):
            stages.append(meta.assign(support=tag,dyads=support.sum(),type=k,observed=values[:,j]))
    write(pd.concat(stages),TAB/'shared_dyad_references.tsv')

def contrasts():
    names=dict(closing_center={CORE[0]:1},opening_center={CORE[2]:1},
            center_contrast={CORE[0]:1,CORE[2]:-1},flank_contrast={CORE[1]:1,CORE[3]:-1},
            frank_centers={FRANK[2]:1,FRANK[0]:-1},frank_flanks={FRANK[3]:1,FRANK[1]:-1},
            U_low_PC={BINS[2]:1,BINS[0]:-1},U_high_PC={BINS[3]:1,BINS[1]:-1},
            U_both_PC={BINS[2]:.5,BINS[0]:-.5,BINS[3]:.5,BINS[1]:-.5})
    return names

def describe(s,tag):
    rows=[]
    lib=s.z[KEYS].to_numpy()
    for nm,contrast in contrasts().items():
        w=pd.Series(contrast).reindex(s.z.index,fill_value=0).values
        ref=w@s.tx
        y=w@lib
        delta=y[4:]-y[:4]
        r=np.ptp(ref)
        ef=delta.mean()
        half=student.ppf(.975,3)*delta.std(ddof=1)/2
        rows.append(dict(support=tag,contrast=nm,mean_ctrl=y[:4].mean(),mean_mut=y[4:].mean(),
             delta=ef,lo=ef-half,hi=ef+half,min_type=s.names[ref.argmin()],max_type=s.names[ref.argmax()],
             min_pp=ref.min(),max_pp=ref.max(),range_pp=r,least_tv=abs(ef)/r,
             batch1=delta[::2].mean(),batch2=delta[1::2].mean(),**dict(zip(s.names,ref))))
    return rows

def joint(s,tag):
    out=[]
    for name,lst in [('atac',CORE),('frank',FRANK),('regional',BINS),('three',CORE+FRANK+BINS)]:
        for b in [0,1,5,100]:
            solved=limits(s,lst,constrain_sites=True,offset=b)
            gap=limits(s,lst,offset=b,minimize_extra=True)
            assert gap is not None
            out.append(dict(support=tag,panel_set=name,offset_limit=b,possible=solved is not None,
                  tv=solved["tv"] if solved else np.nan,slack=gap["residual_allowed"]))
    return out

def analysis(mode):
    y=lab(mode)
    refs=read(TAB/"shared_dyad_references.tsv")
    n=build_system(mode)
    stats=describe(n,"calibrated")
    bounds=joint(n,"calibrated")
    for tag,kws in [('raw',dict(ref='raw')),('half0',dict(split=1)),('half1',dict(split=0)),
                    ('by_region',dict(classes='region')),('by_group',dict(classes='group'))]:
        s=build_system(mode,**kws)
        stats.extend(describe(s,tag));bounds.extend(joint(s,tag))
    data=[]
    for tag,names,h in subsets():
        m=load_npz(DEST/f"{tag}.npz")
        obs=refs[refs.support.eq(tag)]
        z=genotype_summary(obs[obs.type.eq(names[0])].drop(columns=['type','observed']),m@y)
        data.append(z)
        a=obs.pivot(index='panel',columns='type',values='observed').loc[z.panel,names].values
        s=System(names,None,None,a,z.set_index('panel'))
        stats.extend(describe(s,tag));bounds.extend(joint(s,tag))
    results=pd.DataFrame(stats)
    checks=pd.DataFrame(bounds)
    write(pd.concat(data),TAB/f'shared_dyad_lab_{mode}.tsv')
    write(results,TAB/f'contrast_ranges_{mode}.tsv')
    write(checks,TAB/f'common_joint_{mode}.tsv')
    print(results[results.contrast.isin(['center_contrast','flank_contrast'])].iloc[:,:13].round(3).to_string(index=False))
    print(checks[checks.offset_limit.eq(100)].pivot(index='support',columns='panel_set',values='slack').round(3).to_string())

if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("--create",action="store_true")
    p.add_argument("--mode",choices=["sum","mod"],default="sum")
    args=p.parse_args()
    if args.create:create()
    analysis(args.mode)
