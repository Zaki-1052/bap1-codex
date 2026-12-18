# investigations/composition/code/stress.py
"""How strong is the conclusion when developmental states or unmeasured DNA sources are allowed?"""
from mixtures import *
from itertools import product

def early_matrices():
    samples=qc_samples().query("stage=='P12'")
    assert list(samples.condition)==['control']*4+['mutant']*4
    ref=get_grid()
    y=np.empty((len(ref),8),np.float32)
    for i,c in enumerate(AUTO):
        with np.load(C/f'{c}.npz') as f:
            v=f['rates']
            sel=(v>=0).all(axis=(1,2))
            lo,hi=np.searchsorted(ref,np.array([i+1,i+2])*SHIFT)
            assert np.array_equal(ref[lo:hi],(i+1)*SHIFT+f['pos'][sel].astype('i8'))
            y[lo:hi]=v[sel,:8].sum(axis=2)/10.
    df,w=loading()
    m=read(TAB/'marker_sets.tsv')
    a=load_npz(BASE)
    for g,mat,kind in [(df,w,'target'),(m,a,'marker')]:
        z=pd.DataFrame(mat@y,columns=samples.sample_id)
        z['early_control']=z.iloc[:,:4].mean(axis=1)
        z['early_mutant']=z.iloc[:,4:8].mean(axis=1)
        write(pd.concat([g,z],axis=1),TAB/f'P12_{kind}_profiles.tsv')

def add_early(s,keys):
    a=read(TAB/'P12_marker_profiles.tsv').set_index('panel').loc[s.y.index,keys]
    b=read(TAB/'P12_target_profiles.tsv').set_index('panel').loc[s.z.index,keys]
    # These are *bulk* templates of unknown cellular composition. Actual immature states can differ.
    return System(s.names+keys,np.column_stack([s.mx,a]),s.y,np.column_stack([s.tx,b]),s.z)

def omitted(A,lo,hi,bias):
    """Allow arbitrary missing DNA in each group. Its chemistry can differ at every panel.
    z_g = A*w_g + e_g, sum(w_g)<=1 and 0<=e_g<=100*(1-sum(w_g)).
    Constrain the difference to intersect [lo,hi]. Minimize the maximum missing fraction.
    """
    k=A.shape[1]
    p=k*2+2
    # variables w0 (ctrl), w1 (mut), uniform between-group offset, upper bound on unrepresented fraction
    U=np.zeros((4,p))
    U[0,:k]=1;U[1,k:k*2]=1
    U[2:]=-U[:2];U[2:,-1]=-1
    D=np.column_stack([-A,A,np.ones(len(A)),np.zeros(len(A))])
    UB=np.vstack([U,D+100*U[0],-D+100*U[1]])
    rhs=np.r_[1,1,-1,-1,hi+100,-lo+100]
    res=linprog(np.r_[np.zeros(p-1),1],A_ub=UB,b_ub=rhs,bounds=[(0,1)]*(p-2)+[(-bias,bias),(0,1)],method='highs')
    assert res.success and max(UB@res.x-rhs)<1e-6
    m=1-U[:2]@res.x
    assert np.isclose(max(m),res.fun)
    est=D@res.x
    assert (est-100*m[0]<=hi+1e-5).all() and (est+100*m[1]>=lo-1.e-5).all()
    return dict(required=res.fun,offset=res.x[-2],ctrl_unseen=m[0],mut_unseen=m[1],
                ctrl_granule=res.x[0],mut_granule=res.x[k])

def direct(mode,s):
    assert mode=='sum'
    x=s.z.loc[CORE,KEYS].T.to_numpy()
    y=x[:,:2]-x[:,2:]
    pair=y[4:]-y[:4]
    all_signs=np.array(list(product([-1,1],repeat=4)))
    obs=pair.mean(axis=0)
    labels=list(np.where(all_signs==1,"+","-"))
    random=all_signs@pair/4
    tally=(abs(random)>=abs(obs)-1e-7).sum(axis=0)
    signal=s.tx[:4]
    types=pd.DataFrame(dict(cell=s.names,loss_core=signal[0],loss_flank=signal[1],gain_core=signal[2],gain_flank=signal[3],
                     loss_spatial=signal[0]-signal[1],gain_spatial=signal[2]-signal[3],
                     cores=signal[0]-signal[2],flanks=signal[1]-signal[3]))
    write(types,TAB/'atac_reference_summary.tsv')
    p=pd.DataFrame(dict(assignment=[''.join(a) for a in labels],core_difference=random[:,0],flank_difference=random[:,1]))
    write(p,TAB/'atac_genotype_flips.tsv')
    z=pd.DataFrame(dict(ctrl_id=SAMPLES.sample_id.values[:4],mut_id=SAMPLES.sample_id.values[4:],core=pair[:,0],flank=pair[:,1]))
    write(z,TAB/'atac_sex_batch_differences.tsv')
    print("4 pairs",pair.round(3),"signs as extreme",tally,len(all_signs),flush=True)

def off_panel(s):
    # Check the optimizer on examples with known analytic solutions.
    tiny=np.array([[50.,50.]])
    check=omitted(tiny,np.array([10]),np.array([10]),0)
    assert abs(check["required"]-.1)<1e-7
    assert omitted(tiny,np.array([0]),np.array([12]),0)["required"]<1e-7
    res=[]
    for key,panels in [('ATAC',CORE),('development',FRANK),('regional',BINS),('core_panels',CORE+FRANK+BINS),('all',ARMS)]:
        j=s.z.index.get_indexer(panels)
        assert (j>=0).all()
        for slack in [None,0,1,2,3,5]:
            A=s.tx[j]
            lo=s.z.lo.values[j]
            hi=s.z.hi.values[j]
            if slack is not None:
                A=np.vstack([A,s.mx])
                lo=np.r_[lo,s.y.lo.values-slack]
                hi=np.r_[hi,s.y.hi.values+slack]
            for bias in [0.,1.,5.]:
                sol=omitted(A,lo,hi,bias)
                res.append(dict(targets=key,offset_limit=bias,marker_extra=slack,**sol))
    return pd.DataFrame(res)

def early_test(s):
    rows=[]
    for name,extra in [("no_extra",[]),("WT_P12",["early_control"]),("both_P12",["early_control","early_mutant"])]:
        v=add_early(s,extra) if extra else s
        for tag,panels in [('ATAC',CORE),('development',FRANK),('regional',BINS),('core_panels',CORE+FRANK+BINS),('all',ARMS)]:
            for bias in [0,1,5,100]:
                sol=limits(v,panels,constrain_sites=True,offset=bias)
                bad=limits(v,panels,offset=bias,minimize_extra=True)
                assert bad is not None
                rows.append(dict(extra=name,targets=tag,offset_limit=bias,possible=sol is not None,
                         min_extra=bad["residual_allowed"],best_tv=bad['tv'],inferred_offset=bad['offset'],
                         **{i:bad[i] for i in panels},**{k:bad[k] for k in bad if 'early' in k}))
    return pd.DataFrame(rows)

def alternative_fit(mode):
    obs=[]
    for choice in ["all","away"]:
        training=build_system(mode,population=choice)
        for selection in ["all","away"]:
            verify=build_system(mode,population=selection)
            for key in KEYS:
                f,b,e=fit_weights(training.mx,training.y[key].values)
                predict=verify.mx@f+b
                base=verify.y[key].values
                err=(base-predict)
                obs.append(dict(fitted=choice,scored=selection,library=key,
                              rmse=np.sqrt((err**2).mean()),granule=f[0],offset=b,
                              residual_GClow=err[(verify.y.target=='Granule')&(verify.y.arm=='low')].mean(),
                              residual_GChigh=err[(verify.y.target=='Granule')&(verify.y.arm=='high')].mean()))
    d=pd.DataFrame(obs)
    write(d,TAB/f"marker_transfer_{mode}.tsv")
    print(d.assign(group=d.library.str[:2]).groupby(['fitted','scored','group']).mean(numeric_only=True).round(3))

if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("--mode",choices=["sum","mod"],default="sum")
    args=p.parse_args()
    s=build_system(args.mode)
    alternative_fit(args.mode)
    if args.mode=="sum":
        direct(args.mode,s)
        early_matrices()
        e=early_test(s)
        print(e.query("offset_limit==1")[["extra","targets","possible","min_extra","best_tv"]].round(3).to_string(index=False))
        write(e,TAB/"early_tolerance.tsv")
    a=off_panel(s)
    print(a.query("offset_limit==1").pivot(index="targets",columns="marker_extra",values="required").round(4))
    write(a,TAB/f"missing_fraction_{args.mode}.tsv")
