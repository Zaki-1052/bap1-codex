# reviews/mixture_critique/adversarial.py
"""Sensitivity to missing components and panel-specific DNA recovery."""
import itertools
import numpy as np
import pandas as pd
from scipy.optimize import linprog, brentq
from measurements import read, save, OUT, SEVEN, TWELVE


def solve_missing(m,du,dc,granule_floor,offset_cap,limit,allowance,missing):
    """Minimize the largest unknown fraction, fitting both genotype effects.

    Columns of m are A and B percentages. The last two columns of variables
    for each condition are amount of A, B percentage attributed to missing
    DNA, before dividing by its fraction. Distinct missing populations can
    exchange between conditions. TV charges them as disjoint.
    """
    k=len(m)
    n=3*k+8
    basis=np.eye(n)
    ctrl=basis[:k]; mut=basis[k:2*k]; diffs=basis[2*k:3*k]
    unknown_c,unknown_m,ca,cb,ma,mb,offset,upper=basis[3*k:]
    eq=[ctrl.sum(0)+unknown_c,mut.sum(0)+unknown_m]
    vals=[1.,1.]
    le=[]; rhs=[]
    def constrain(v,r=0):
        le.append(v);rhs.append(r)
    for u in [unknown_c,unknown_m]:
        constrain(u-upper)
    for i in range(k):
        constrain(ctrl[i]-mut[i]-diffs[i])
        constrain(mut[i]-ctrl[i]-diffs[i])
    constrain(diffs.sum(0)+unknown_m+unknown_c,2*limit)
    constrain(-ctrl[0],-granule_floor)
    constrain(-mut[0],-granule_floor)
    if missing in ('ctrl','mut'):
        constrain(unknown_m if missing=='ctrl' else unknown_c)
    if missing=='bounded':
        # Relaxation using the most permissive earlier bulk envelope in each panel.
        # No association required between the A and B values at the same age.
        for z,x,y in [(unknown_c,ca,cb),(unknown_m,ma,mb)]:
            for j,w in enumerate([x,y]):
                constrain(dc[0,j]*z-w)
                constrain(w-dc[1,j]*z)
    for j,(wc,wm) in enumerate([(ca,ma),(cb,mb)]):
        constrain(wc-100*unknown_c)
        constrain(wm-100*unknown_m)
        value=m[:,j]@(mut-ctrl)+wm-wc+offset
        constrain(value,du[j]+allowance)
        constrain(-value,-du[j]+allowance)
    bounds=[(0,None)]*n
    bounds[-2]=(-offset_cap,offset_cap)
    r=linprog(upper,A_ub=le,b_ub=rhs,A_eq=eq,b_eq=vals,bounds=bounds,method='highs')
    if r.status==2:return dict(success=False)
    assert r.success,r
    np.testing.assert_allclose(eq@r.x,vals,atol=1e-8)
    assert np.max(le@r.x-rhs)<=1e-7
    u=unknown_c@r.x; w=unknown_m@r.x
    a,b=ctrl@r.x,mut@r.x
    f=(np.abs(b-a).sum()+u+w)/2
    raw=np.array([[ca@r.x,cb@r.x],[ma@r.x,mb@r.x]])
    restored=(b-a)@m+raw[1]-raw[0]+offset@r.x
    assert np.max(np.abs(du-restored))<=allowance+1e-7
    assert f<=limit+1e-8 and r.fun<=1+1e-8
    if missing!='bounded' and offset_cap==100 and limit==1:
        d=m[:,0]-m[:,1]
        denominator={'either':200-np.ptp(d),'ctrl':100-d.max(),'mut':100+d.min()}[missing]
        numerator=du[1]-du[0]-2*allowance-(1-granule_floor)*np.ptp(d)
        expected=max(0,numerator/denominator)
        np.testing.assert_allclose(r.fun,expected,atol=1e-8)
    names=TWELVE[:len(m)]
    out=dict(success=True,maximum_missing=r.fun,missing_c=u,missing_m=w,
             tv=f,offset_in_solution=offset@r.x,fitted_A=restored[0],fitted_B=restored[1])
    for j,(g,un,v) in enumerate([('ctrl',u,a),('mut',w,b)]):
        out.update({f'{g}_{name}':x for name,x in zip(names,v)})
        if un>1e-8:
            out.update({f'{g}_other_{panel}':raw[j,o]/un for o,panel in enumerate('AB')})
    return out


def maximum(m,R):
    """Maximize d = m_A @ p - m_B @ q under max(p/q)/min(p/q) <= R.

    Conditional on the minimum ratio t, represent (p,q) by nonnegative
    endpoint masses on rays (t,1),(Rt,1) for every class. Two normalizations
    imply an optimum with support on at most two rays. Search ordered pairs.
    """
    assert R>=1 and np.isfinite(m).all()
    best=max((a-b,i,i,1.,1.) for i,(a,b) in enumerate(m))
    if R==1:return best
    for i,j in itertools.permutations(range(len(m)),2):
        a,b=m[i]-m[j]
        if a<=0 or b<=0:continue
        q=(np.sqrt(R*a/b)-1)/(R-1)
        if 0<q<1:
            p=R*q/(1+(R-1)*q)
            d=m[j,0]-m[j,1]+a*p-b*q
            best=max(best,(d,i,j,p,q))
    return best


def allowed_span(m,R):
    return maximum(m,R)[0]+maximum(-m,R)[0]


def solve_odds(m,target):
    base=np.ptp(m[:,0]-m[:,1])
    extreme=np.ptp(m[:,0])+np.ptp(m[:,1])
    np.testing.assert_allclose(allowed_span(m,1),base)
    if target<=base:return 1.
    if target>=extreme:return np.inf
    R=brentq(lambda x:allowed_span(m,x)-target,1.,1e5)
    np.testing.assert_allclose(allowed_span(m,R),target,atol=1e-7)
    return R


def validate():
    # Perfect concordance across two classes gives an analytic check on the odds limit.
    test=np.array([[100.,100.],[0.,0.]])
    for R in (1.,1.5,2.,4.,9.,25.,100.):
        np.testing.assert_allclose(allowed_span(test,R),200*(np.sqrt(R)-1)/(np.sqrt(R)+1))
    rng=np.random.default_rng(47802)
    for k in range(30):
        m=rng.uniform(0,100,size=(5,2))
        Y=rng.uniform(1.,8.)
        q=rng.dirichlet(np.repeat(.6,len(m)),3000)
        p=q*rng.uniform(1,Y,size=q.shape)
        p=p/p.sum(1)[:,None]
        assert (p@m[:,0]-q@m[:,1]).max()<=maximum(m,Y)[0]+1e-9
    print('Analytic and simulated odds checks passed')


def requirement(m,du,dc,tags,raw_names,odds):
    for label,profiles in [('cells',m),('cells_P12',np.vstack([m,dc[0]]))]:
        for tolerance in [0.,1.,3.,5.]:
            target=max(0.,du[1]-du[0]-2*tolerance)
            R=solve_odds(profiles,target)
            row=dict(**tags,mixture=label,tolerance=tolerance,target=target,needed_R=R,
                     base=allowed_span(profiles,1),span_at_1_25=allowed_span(profiles,1.25),
                     span_at_2=allowed_span(profiles,2),span_at_4=allowed_span(profiles,4))
            for g,matrix in [('ctrl',profiles),('mut',-profiles)]:
                if not np.isfinite(R):continue
                d,i,j,p,q=maximum(matrix,R)
                row.update({f'{g}_{k}':v for k,v in dict(class_1=raw_names[i],class_2=raw_names[j],
                                arm_A_class1=p,arm_B_class1=q,extreme_d=(1 if g=='ctrl' else -1)*d).items()})
            odds.append(row)


def main():
    validate()
    profiles=read(OUT/'profiles.tsv')
    pools=read(OUT/'pools.tsv')
    miss=[]; odds=[]; recap=[]
    for spec,names in [('shared7',SEVEN),('shared12',TWELVE)]:
        for fold in ['mean',11,12,21,22]:
            ref=profiles[profiles.spec==spec]
            data=pools[pools.spec==spec]
            if fold!='mean':
                ref=ref[ref.screen==fold];data=data[data.screen==fold]
            m=ref.groupby(['cell','arm'])['mean'].mean().unstack().loc[names,['A','B']].to_numpy()
            tab=data.groupby(['age','arm'])[['ctrl','mut','change']].mean()
            du=tab.loc['adult','change'].to_numpy()
            dc=np.stack([tab.loc[t,'ctrl'].to_numpy() for t in ['P12','adult']])
            assert np.all(dc[1]>=dc[0])
            tags=dict(spec=spec,screen=fold)
            requirement(m,du,dc,tags,[*names,'P12'],odds)
            d=du[1]-du[0]
            span=np.ptp(m[:,0]-m[:,1])
            for tv in [1.,.5,.3,.2,.1,0.]:
                gap=max(0,d-tv*span)
                # Lower bounds if unknown source-specific or assay errors absorb the residual.
                recap.append(dict(**tags,tv_cap=tv,residual=gap,
                     reference_error_per_arm=gap/(4*tv) if tv>0 else np.nan,
                     observed_error_per_effect=gap/2,
                     recovery_ratio_per_group=((1+gap/400)/(1-gap/400))**2,
                     recovery_ratio_mutant_only=((1+gap/200)/(1-gap/200))**2))
            for floor,limit,offset,tolerance,side in itertools.product(
                    [0.,.7],[1.,.3,.15],[100.,1.,0.],[0.,1.],['either','ctrl','mut','bounded']):
                query=dict(**tags,granule_floor=floor,tv_limit=limit,offset_cap=offset,tolerance=tolerance,side=side)
                miss.append({**query,**solve_missing(m,du,dc,floor,offset,limit,tolerance,side)})
    df=save(miss,'missing_profiles.tsv.gz')
    print(df[(df.screen=='mean')&(df.spec=='shared7')&(df.tolerance==0)&(df.tv_limit==1)&(df.granule_floor==0)][[
        'offset_cap','side','maximum_missing','tv','offset_in_solution','ctrl_other_A','ctrl_other_B','mut_other_A','mut_other_B']].round(3))
    print(save(odds,'recovery_ratios.tsv').query("screen=='mean' and tolerance==0").T)
    print(save(recap,'measurement_sensitivity.tsv').query("screen=='mean'"))


if __name__=='__main__': main()
