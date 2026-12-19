# reviews/mixture_critique/joint.py
"""Check how the opponent's unseen populations would need to vary across the panels."""
import itertools
import numpy as np
from scipy.optimize import brentq,linprog

from measurements import read,save,OUT,SEVEN
from heldout import BOOT


def least_missing(m,d,cap,tolerance,side,offset):
    # Unknown amounts are the unfilled fractions of each simplex.
    # Each missing population can independently have any rate in any
    # disjoint panel, so its net contribution ranges from -100c to +100m.
    k=len(m)
    basis=np.eye(3*k+2)
    c=basis[:k]; u=basis[k:2*k]; shared=basis[2*k:3*k]
    peak,bias=basis[-2:]
    a=c.sum(0);b=u.sum(0)
    ub=[a,b,-a-peak,-b-peak,-shared.sum(0)]
    lim=[1.,1.,-1.,-1.,cap-1]
    for p in (c,u):
        ub.extend(shared-p);lim.extend(np.zeros(k))
    if side!='either':
        ub.append(-a if side=='mut' else -b)
        lim.append(-1.)
    projection=m.T@(u-c)+bias
    for v,goal in zip(projection,d):
        ub.extend([v+100*a,-v+100*b])
        lim.extend([100+goal+tolerance,100-goal+tolerance])
    bounds=[(0,1)]*(3*k+1)+[(-offset,offset)]
    fit=linprog(peak,A_ub=ub,b_ub=lim,bounds=bounds,method='highs')
    if fit.status==2:return dict(compatible=False)
    assert fit.success
    x=fit.x
    assert np.max(ub@x-lim)<=1e-7
    tv=1-np.minimum(c@x,u@x).sum()
    residual=d-projection@x
    assert tv<=cap+1e-8
    assert residual.max()<=100*(1-b@x)+tolerance+1e-6
    assert residual.min()>=-100*(1-a@x)-tolerance-1e-6
    return dict(compatible=True,least_missing=fit.fun,tv=tv,ctrl_unknown=1-a@x,mut_unknown=1-b@x,
                offset=bias@x,**dict(zip(['ctrl_'+z for z in SEVEN],c@x)),
                **dict(zip(['mut_'+z for z in SEVEN],u@x)))


def joint():
    data=read(OUT/'chromosome_sums.tsv.gz')
    data=data[(data.spec=='shared7')&(data.unit=='mean')&(data.assay=='evoC')]
    baseline=read(OUT/'missing_profiles.tsv.gz')
    rows=[]; checks=[]; levels=[]; held=[]
    for screen,s in data.groupby('screen'):
        arr={};raw=[]
        for panel in ['A','B']:
            def matrix(pct):
                z=s[(s.pct==pct)&(s.panel==panel)].set_index('chrom').loc[np.arange(1,20)]
                return z[['windows','ctrl','mut',*SEVEN]].to_numpy(float)
            top=matrix(10)
            all_rows=matrix(100)
            assert np.all(all_rows>=top)
            values=[]
            for rule,r in [('full',all_rows),('tenth',top),('rest',all_rows-top)]:
                t=BOOT@r
                x=t[:,1:]/t[:,:1]
                values.append(x[0])
                levels.append(dict(screen=screen,panel=panel,region=rule,windows=int(t[0,0]),
                    **dict(zip(['ctrl','mut',*SEVEN],x[0]))))
                if rule=='tenth':raw.append(x)
            arr[panel]=np.vstack(values)
        held.append(raw)
        for rule,subset in [('full',[0]),('tenth',[1]),('disjoint',[1,2])]:
            source=np.vstack([arr[arm][subset] for arm in ['A','B']])
            m=source[:,2:].T
            du=source[:,1]-source[:,0]
            for cap,error,side,offset in itertools.product([1.,.3,.2],[0.,1.,3.,5.],['either','mut','ctrl'],[100.,0.]):
                tag=dict(screen=screen,region=rule,tv_cap=cap,tolerance=error,side=side,offset_cap=offset)
                answer=least_missing(m,du,cap,error,side,offset)
                rows.append({**tag,**answer})
                if rule=='full' and error<=1 and cap in (1.,.3):
                    compare=baseline[(baseline.spec=='shared7')&(baseline.screen==str(screen))&
                       (baseline.granule_floor==0)&(baseline.tv_limit==cap)&(baseline.offset_cap==offset)&
                       (baseline.tolerance==error)&(baseline.side==side)]
                    assert len(compare)==1 and compare.success.item()==answer['compatible']
                    if answer['compatible']:
                        np.testing.assert_allclose(answer['least_missing'],compare.maximum_missing.item(),atol=1e-8)
    print('Checked alternative LP against original on full groups')
    save(levels,'joint_profiles.tsv')
    results=save(rows,'joint_missing.tsv')
    print(results.query("tolerance==0 and offset_cap==0").groupby(['region','side','tv_cap']).least_missing.agg(
        ['count','min','mean','max']).round(4).to_string())
    x=np.array(held)
    for name,v in [('shared_profiles',x.mean(0,keepdims=True)),('independent_by_split',x)]:
        a,b=v[:,0],v[:,1]
        d=b[:,:,1]-b[:,:,0]-a[:,:,1]+a[:,:,0]
        for label,span in [('common',np.ptp(a[:,:,2:]-b[:,:,2:],axis=2)),
                           ('free_by_panel',np.ptp(a[:,:,2:],axis=2)+np.ptp(b[:,:,2:],axis=2))]:
            for term,vals in [('span',span),('contrast',d),('gap',d-span)]:
                estimates=vals.mean(0)
                lo,hi=np.quantile(estimates[1:],[.025,.975])
                checks.append(dict(folds=name,recovery=label,term=term,value=estimates[0],lower=lo,upper=hi))
    print(save(checks,'independent_recovery.tsv').round(3).to_string(index=False))


def missing_support():
    tab=read(OUT/'coverage_profiles.tsv.gz')
    rows=[]
    for (n,rule,screen),z in tab[tab.case=='all'].groupby(['classes','rule','screen']):
        y=z.pivot(index='cell',columns='arm',values=['lower','weight_missing'])
        cells=list(y.index)
        lower=y['lower'][['A','B']].to_numpy()
        missing=y['weight_missing'][['A','B']].to_numpy()
        assert (missing<1).all()
        center=lower/(1-missing)
        change=z.groupby('arm').apply(lambda u:u.mut.mean()-u.ctrl.mean(),include_groups=False)
        target=change.B-change.A
        for model in ['any','lose_granule']:
            def limit(eps):
                bot=lower+missing*np.maximum(center-eps,0)
                top=lower+missing*np.minimum(center+eps,100)
                diff=(top[:,0]-bot[:,1])[:,None]-(bot[:,0]-top[:,1])[None,:]
                np.fill_diagonal(diff,0.)
                return diff.max() if model=='any' else diff[cells.index('Granule')].max()
            if target>limit(100):req=np.inf
            elif target<=limit(0):req=0.
            else:req=brentq(lambda e:limit(e)-target,0.,100.)
            rows.append(dict(classes=n,rule=rule,screen=screen,model=model,target=target,
                 span_at_0=limit(0),span_at_5=limit(5),span_at_10=limit(10),span_at_20=limit(20),
                 span_at_100=limit(100),required_deviation=req,target_over_max=target/limit(100)))
    print(save(rows,'missing_dyads.tsv').query("rule=='all'").round(3).to_string(index=False))


if __name__=='__main__':
    joint()
    missing_support()
