# investigations/composition/code/mixtures.py
"""Falsification tests for changes in the mixture of adult cerebellar cell classes.

This asks whether ANY shift among measured classes can jointly account for the signals.
Bounds describe a model under chosen tolerances. They are not confidence intervals on abundance.
"""
from markers import *
from scipy.optimize import linprog, minimize
from dataclasses import dataclass

CORE=['atac_loss_core','atac_loss_flank','atac_gain_core','atac_gain_flank']
FRANK=['frank_Early_core','frank_Early_flank','frank_Late_core','frank_Late_flank']
BINS=['U1_P1','U1_P5','U5_P1','U5_P5']
SITES=['ub_gain_core','ub_gain_flank','ub_loss_core','ub_loss_flank','ac_gain_core','ac_loss_core']
EXTRA=['atac_other_core','atac_other_flank','frank_Both_core','frank_Neither_core']
ARMS=CORE+FRANK+BINS+SITES+EXTRA

@dataclass
class System:
    names:list
    mx:np.ndarray
    y:pd.DataFrame
    tx:np.ndarray
    z:pd.DataFrame

def build_system(mode,population='away',arm='both',classes='all',ref='calibrated',split=None):
    names={'all':NAMES,'broad':MAJOR,'region':GEXT+NAMES[1:],'group':CGROUPS+NAMES[1:]}[classes]
    m=read(TAB/f"lab_markers_{mode}.tsv")
    m=m[m.population.eq(population)]
    if arm!='both':m=m[m.arm.eq(arm)]
    if split is not None:m=m[m.train.eq(split)]
    y=m.set_index("panel")
    z=read(TAB/f"lab_targets_{mode}.tsv").set_index("panel").loc[ARMS]
    mr=read(TAB/f"reference_markers_{mode}.tsv")
    assert (mr['half']==1-mr.train).all()
    mx=mr.pivot(index="panel",columns="type",values=ref).loc[y.index,names]
    tr=read(TAB/f"reference_targets_{mode}.tsv",dtype={'half':str})
    test="pooled" if split is None else str(1-split)
    tx=tr[tr.half.eq(test)].pivot(index="panel",columns="type",values=ref).loc[z.index,names]
    assert np.isfinite(tx.values).all() and np.isfinite(mx.values).all()
    return System(names,mx.to_numpy(),y,tx.to_numpy(),z)

def fit_weights(A,y,offset_lim=5):
    # Separate nonnegative least squares on a simplex, allowing a common platform offset per library.
    # Optimize on fractions for numerical conditioning. The model is linear and convex.
    k=A.shape[1]
    B=np.column_stack((A/100.,np.ones(len(A))))
    b=y/100.
    def obj(x):
        err=B@x-b
        return err@err
    def grad(x):return 2*(B.T@(B@x-b))
    constraint=dict(type='eq',fun=lambda x:x[:-1].sum()-1,jac=lambda x:np.r_[np.ones(k),0])
    res=minimize(obj,np.r_[np.full(k,1/k),0.],jac=grad,method='SLSQP',
           bounds=[(0.,1.)]*k+[(-offset_lim/100,offset_lim/100)],constraints=constraint,
           options={'ftol':1e-13,'maxiter':500})
    assert res.success and abs(res.x[:-1].sum()-1)<1e-7 and res.x.min()>=-offset_lim/100-1e-8,res.message
    return res.x[:-1],res.x[-1]*100,100*np.sqrt(res.fun/len(y))

def estimates(s,info):
    pieces=[]
    m=[];t=[]
    for k in KEYS:
        f,b,e=fit_weights(s.mx,s.y[k].values)
        pieces.append(dict(**info,library=k,offset_pp=b,rmse_pp=e,**dict(zip(s.names,f))))
        m.append(s.mx@f+b)
        t.append(s.tx@f+b)
    x=pd.DataFrame(pieces)
    pred=genotype_summary(pd.DataFrame(dict(panel=s.z.index)),np.asarray(t).T)
    pred=pred.assign(**info,observed=s.z.delta.values,observed_lo=s.z.lo.values,observed_hi=s.z.hi.values)
    pred['residual']=pred.observed-pred.delta
    markers=genotype_summary(pd.DataFrame(dict(panel=s.y.index)),np.asarray(m).T)
    markers=markers.assign(**info,original=s.y.delta.values,observed_lo=s.y.lo.values,observed_hi=s.y.hi.values,
         reference_target=s.y.target.values,observed_control=s.y.control.values,observed_mutant=s.y.mutant.values)
    return x,pred,markers

def exchange_limits(s):
    tab=[]
    for i,tag in enumerate(s.z.index):
        vals=s.tx[i]
        d=s.z.delta.iloc[i]
        g=s.z.iloc[i]
        denom=vals.max()-vals.min()
        near=max(0,g.lo,-g.hi)
        tab.append(dict(panel=tag,ctrl=g.control,mutant=g.mutant,delta=d,lo=g.lo,hi=g.hi,
           min_type=s.names[vals.argmin()],max_type=s.names[vals.argmax()],min_pp=vals.min(),
           max_pp=vals.max(),range_pp=denom,min_exchange=abs(d)/denom,min_exchange_near=near/denom))
    return pd.DataFrame(tab)

def limits(s,sites,*,marker_slack=None,offset=1,level_slack=None,constrain_sites=False,minimize_extra=False,
              optimize_target=None,marker_margin=True,relax_marker=False):
    """Variables: control and mutant compositions, absolute increments, constant genotype offset, extra tolerance.
    With no level limits, different absolute platform backgrounds by marker cancel exactly.
    """
    k=len(s.names);p=k*3+2
    A=[];B=[]
    def put(a,b):
        A.append(np.atleast_2d(a));B.append(np.atleast_1d(b))
    def delta(x):
        return np.column_stack([-x,x,np.zeros_like(x),np.ones(len(x)),np.zeros(len(x))])
    def response(x,y,slack,expand,margin):
        a=delta(x)
        lo,hi=(y.lo.to_numpy(),y.hi.to_numpy()) if margin else (y.delta.to_numpy(),)*2
        v=np.vstack([a,-a])
        if expand:v[:,-1]=-1
        put(v,np.r_[hi,-lo]+slack)
    eq=np.zeros((2,p));eq[0,:k]=1;eq[1,k:2*k]=1
    ineq=np.column_stack([-np.eye(k),np.eye(k),-np.eye(k),np.zeros((k,2))])
    put(ineq,np.zeros(k))
    if marker_slack is not None:
        response(s.mx,s.y,marker_slack,minimize_extra and relax_marker,marker_margin)
    if level_slack is not None:
        for j,key0 in enumerate(['control','mutant']):
            z=np.zeros((len(s.mx),p))
            z[:,j*k:(j+1)*k]=s.mx
            if j:z[:,-2]=1
            a=s.y[key0].to_numpy()
            put(np.vstack([z,-z]),np.r_[a,-a]+level_slack)
    if constrain_sites or (minimize_extra and not relax_marker):
        idx=s.z.index.get_indexer(sites)
        assert (idx>=0).all()
        response(s.tx[idx],s.z.iloc[idx],0,minimize_extra and not relax_marker,True)
    cost=np.zeros(p)
    if optimize_target is not None:
        target,sign=optimize_target
        cost=delta(s.tx[[s.z.index.get_loc(target)]])[0]*sign
    elif minimize_extra:
        cost[-1]=1
    else:
        cost[2*k:3*k]=1
    ub=np.vstack(A);lim=np.concatenate(B)
    bounds=[(0,1)]*(3*k)+[(-offset,offset),(0,None) if minimize_extra else (0,0)]
    res=linprog(cost,A_ub=ub,b_ub=lim,A_eq=eq,b_eq=[1.,1.],bounds=bounds,method='highs')
    if res.status==2:return None
    if not res.success:raise RuntimeError(res.message)
    x=res.x
    assert np.max(abs(eq@x-1))<1e-6 and np.max(ub@x-lim)<1e-6
    d=x[k:2*k]-x[:k]
    tv=np.abs(d).sum()/2.
    if optimize_target is None and not minimize_extra:
        assert np.isclose(tv,res.fun,atol=1e-6)
    return dict(objective=res.fun,tv=tv,offset=x[-2],residual_allowed=x[-1],
                 **{f'ctrl_{n}':x[j] for j,n in enumerate(s.names)},
                 **{f'mut_{n}':x[j+k] for j,n in enumerate(s.names)},
                 **dict(zip(s.z.index,s.tx@d+x[-2])))

def simulation_tests():
    # Synthetic validation only. The two cell profiles differ by 50 points in marker X.
    # A 10-point change requires moving 0.20 of the mixture and predicts −4 at the test site.
    def frame(dx,label):
        return pd.DataFrame(dict(lo=[dx],hi=[dx],delta=[dx]),index=[label])
    s=System(["A","B"],np.array([[20.,70.]]),frame(10.,"X"),np.array([[80.,60.]]),frame(-4.,"T"))
    sol=limits(s,['T'],marker_slack=0,offset=0,constrain_sites=True)
    assert abs(sol["tv"]-.2)<1e-7
    assert abs(limits(s,[],marker_slack=0,offset=0,optimize_target=("T",1))["T"]+4)<1e-7
    assert abs(limits(s,[],marker_slack=0,offset=0,optimize_target=("T",-1))["T"]+4)<1e-7
    s.z=frame(2.,"T")
    assert limits(s,['T'],marker_slack=0,offset=0,constrain_sites=True) is None
    assert abs(limits(s,['T'],marker_slack=0,offset=0,minimize_extra=True)['residual_allowed']-6)<1e-7
    print("Two-type checks passed",flush=True)

def main(mode):
    simulation_tests()
    versions=[
            ('primary',{}),('all_tiles',dict(population='all')),('low',dict(arm='low')),('high',dict(arm='high')),
            ('region',dict(classes='region')),('group',dict(classes='group')),('broad',dict(classes='broad')),
            ('raw',dict(ref='raw')),('train0',dict(split=0)),('train1',dict(split=1))]
    sims=[];ranges=[];fits=[];single=[];extremes=[]
    for tag,kwargs in versions:
        s=build_system(mode,**kwargs)
        fits.append(estimates(s,dict(spec=tag)))
        single.append(exchange_limits(s).assign(spec=tag))
        offsets=[0,1,5] if tag=='primary' else [1]
        for off in offsets:
            info=dict(spec=tag,offset_limit=off)
            for joint,rr in [('closed_center',CORE[:1]),('closed',CORE[:2]),('atac',CORE),
                    ('frank',FRANK),('regional',BINS),('atac_frank',CORE+FRANK),('all',ARMS)]:
                # First, how much substitution is required without any marker constraints?
                sol=limits(s,rr,offset=off,constrain_sites=True)
                extra=limits(s,rr,offset=off,minimize_extra=True)
                assert extra is not None
                # Next, what minimum extra marker discrepancy permits the target data?
                mm=limits(s,rr,marker_slack=0,offset=off,constrain_sites=True,minimize_extra=True,relax_marker=True)
                assert (sol is None)==(mm is None)
                ranges.append(dict(**info,panel_set=joint,possible=sol is not None,
                          least_tv=sol['tv'] if sol else np.nan,min_marker_slack=mm["residual_allowed"] if mm else np.nan,
                          min_site_slack=extra["residual_allowed"]))
                for what,ans in [('min_tv',sol),('min_site_slack',extra),('min_marker_slack',mm)]:
                    if ans is not None:sims.append(dict(**info,panel_set=joint,objective_name=what,**ans))
            levels=[None,10,5] if tag=="primary" and off==1 else [None]
            for level in levels:
                for err in [0,1,2,3,5]:
                    allowed=limits(s,[],offset=off,marker_slack=err,level_slack=level)
                    for target in (ARMS if tag=='primary' else [CORE[0],CORE[2],FRANK[0],FRANK[2]]):
                        row=dict(**info,level_slack=level,marker_slack=err,feasible=allowed is not None,
                             panel=target,observed=s.z.loc[target,"delta"],lo=s.z.loc[target,"lo"],hi=s.z.loc[target,"hi"])
                        if allowed:
                            for what,direction in [('min',1),('max',-1)]:
                                sol=limits(s,[],offset=off,marker_slack=err,level_slack=level,
                                           optimize_target=(target,direction))
                                assert sol is not None
                                row[what]=sol[target]
                                if target==CORE[0] and what=='max':
                                    sims.append(dict(**info,level_slack=level,marker_slack=err,panel_set=target,
                                             objective_name="max_by_markers",**sol))
                            assert row['max']+1.e-7>=row['min']
                        extremes.append(row)
    for k,file in enumerate(["weights","predictions","marker_fit"]):
        x=pd.concat([f[k] for f in fits],ignore_index=True)
        write(x,TAB/f"mixture_{file}_{mode}.tsv")
        if file=="predictions":
            print(x.query("spec=='primary'")[["panel","observed","delta","residual"]].round(3).to_string(index=False))
    r=pd.DataFrame(ranges)
    shown=r.query("spec=='primary' and offset_limit<=1")
    print(shown.round(3).to_string(index=False))
    e=pd.DataFrame(extremes)
    print(e.query("spec=='primary' and panel=='atac_loss_core' and offset_limit==1").round(3).to_string(index=False))
    for key,v in [('exchange',pd.concat(single)),('joint',r),('extremes',e),('solutions',pd.DataFrame(sims))]:
        write(v,TAB/f"mixture_{key}_{mode}.tsv")

if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("--mode",choices=["sum","mod"],default="sum")
    main(p.parse_args().mode)
