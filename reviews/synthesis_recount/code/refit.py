# reviews/synthesis_recount/code/refit.py
"""Recover the balance from controls alone using Newton steps in orthonormal coordinates."""
from screen import *
import scipy.special as sc
from scipy.linalg import helmert,solve
import time

def covariates(reg,d,y,r,fold):
    x=pd.DataFrame(index=reg.index)
    x['prom']=reg.prom
    x['island']=reg.island
    x['log_length']=np.log(reg.end-reg.start)
    x['log_n_centers']=np.log(reg.n_atac+1)
    x['neighbors']=np.log(reg.active25+1)
    for z in PRIMARY:
        v=d[z]
        x[z+'_density']=np.log(v.nref+1)
        x[z+'_gc']=(v.nC+v.nG)/v.width
        x[z+'_readable']=v.readable/v.width
        x[z+'_frac']=v.nCG/v.nref
        for a,base in [('early',0),('adult',8)]:
            for name in ['T','H']:
                label=z+'_'+a+'_'+name
                x[label]=(v[name+str(base+fold)]+v[name+str(base+2+fold)])*.5
                if name=='T':x[label+'_sq']=x[label]**2
    for k in ['k27','ac','ub']:
        x[k+'_p']=y['full','P12',k,'ctrl']
    for k,z in product(['k4','k27','atac','k36me2'],['core','outer']):
        x[k+'_'+z]=y[z,'adult',k,'ctrl']
    for k,z in product(MK,['full','outer']):
        x[k+'_'+z]=y[z,k,getattr(r,'cal_'+k),'ctrl']
    return x

def solve_weights(data,types,categories=GROUPS):
    ix=[np.where(types==g)[0] for g in categories]
    assert min(len(s) for s in ix)>0
    X=data.to_numpy(float)
    assert np.all(np.isfinite(X))
    X=(X-X.mean(0))/np.where(X.std(0)<1e-7,1.,X.std(0))
    p=X.shape[1]
    ridge=.003
    H=helmert(len(categories))
    state=np.zeros((H.shape[0],p))
    parts=[X[l] for l in ix]
    def calc(z,hessian):
        b=H.T@z
        obj=.5*ridge*np.sum(z**2)
        raw=[]
        W=np.empty(X.shape[0])
        hess=ridge*np.eye(z.size) if hessian else None
        for j,sub in enumerate(parts):
            scores=sub@b[j]
            obj+=sc.logsumexp(scores)
            if hessian:
                w=sc.softmax(scores)
                v=w@sub
                delta=sub-v
                hess+=np.kron(np.outer(H[:,j],H[:,j]),(delta.T*w)@delta)
                raw.append(v)
                W[ix[j]]=w
        if hessian:
            g=H@np.stack(raw)+ridge*z
            return obj,g,hess,W
        return obj
    for it in range(80):
        prev,g,hess,w=calc(state,True)
        if np.abs(g).max()<1.e-7:break
        step=solve(hess,g.ravel(),assume_a='pos').reshape(state.shape)
        sweep=1
        while calc(state-sweep*step,False)>prev-.01*sweep*np.sum(g*step):
            sweep*=.5
            assert sweep>1.e-9
        state-=sweep*step
    assert np.abs(g).max()<1.e-7
    return w

def outcomes(d,y,rot,fold,rows,weights):
    out=dict(n=len(rows),ess=1/(weights@weights),largest=weights.max())
    assert abs(weights.sum()-1)<1.e-8
    for z in PRIMARY:
        t=d[z].loc[rows]
        for k in ['CAC','CC']:
            out[z+'_'+k]=weights@(t[k+'_mut']-t[k+'_ctrl']).to_numpy()
        for stage,off in [('adult',8),('P12',0)]:
            ctls=[off+1-fold,off+3-fold]
            a=weights@t[[f'T{i+4}' for i in ctls]].values
            b=weights@t[[f'T{i}' for i in ctls]].values
            out[z+'_'+stage]=(a-b).mean()
            out[z+'_'+stage+'_base']=b.mean()
        for k in MK:
            date=getattr(rot,'test_'+k)
            out[z+'_'+k]=weights@(y[z,k,date,'mut']-y[z,k,date,'ctrl']).loc[rows].values
        for k in ['k4','k36me2','k27','atac']:
            out[z+'_'+k]=weights@(y[z,'adult',k,'mut']-y[z,'adult',k,'ctrl']).loc[rows].values
    return out

def main():
    versions()
    print('bioframe',im.version('bioframe'))
    peaks,d=centers()
    y,gen,eligible,samples=signal(peaks)
    computed,rotations=reconstruct(peaks,gen,eligible,samples)
    basis=allocations()
    assert not basis.duplicated(['rot','fold','row']).any()
    models=[
        ('original','depth','group'),
        ('shared_controls_removed','depth','group'),
        ('spatially_disjoint','depth','group'),
        ('plot_multipliers','plot','group'),
        ('rank','depth','rank'),
        ('rank_plot_multipliers','plot','rank'),
        ('rank_per_library','geo','rank')]
    rows=[]
    for rec in rotations.itertuples():
        start=time.monotonic()
        for fold in [0,1]:
            x=covariates(peaks,d,y,rec,fold)
            for variant,selection,group in models:
                arm=computed[rec.split,selection,group]
                v=arm[arm!='other']
                if variant=='spatially_disjoint':
                    v=v[peaks.loc[v.index,'no_overlap']]
                cov=x.loc[v.index]
                if variant=='shared_controls_removed':
                    cov=cov.drop(columns=[k+'_'+z for k,z in product(['k4','k36me2','k27'],['core','outer'])])
                n=solve_weights(cov,v.to_numpy())
                for gr in GROUPS:
                    ix=v.eq(gr).to_numpy()
                    loc=v.index[ix]
                    w=n[ix]
                    if variant=='original':
                        expected=basis.query("rot==@rec.Index and fold==@fold and group==@gr").set_index('row')
                        assert set(loc)==set(expected.index)
                        q=expected.loc[loc,'w'].to_numpy()
                        differ=np.abs(q-w)
                        weights_gap=max(differ)
                        l1=sum(differ)
                    else:
                        weights_gap=l1=np.nan
                    result=outcomes(d,y,rec,fold,loc,w)
                    rows.append(dict(variant=variant,rot=rec.Index,split=rec.split,fold=fold,group=gr,
                                     max_weight_error=weights_gap,weight_l1=l1,**result))
        print('Rotation',rec.Index,'seconds',round(time.monotonic()-start,2))
    t=pd.DataFrame(rows)
    write(t,'refits.tsv.gz')
    assert t.max_weight_error.max()<1.e-4
    print('Recalculated maximum weight error',t.max_weight_error.max(),'largest L1 gap',t.weight_l1.max())
    h=t.groupby(['variant','group']).mean(numeric_only=True)
    u=h.reset_index()
    write(u,'refit_means.tsv')
    print(h[['n','ess','core_adult','mid_adult','outer_adult','core_CAC','mid_CAC','outer_CAC']].round(3).to_string())
    diffs=[]
    for a,b in [('U','neither'),('both','A'),('A','neither'),('both','U'),('A','U')]:
        z=t.set_index(['variant','rot','fold','group']).drop(columns='split')
        q=z.xs(a,level='group')-z.xs(b,level='group')
        q=q.reset_index()
        q['contrast']=a+'_vs_'+b
        diffs.append(q)
    dif=pd.concat(diffs,ignore_index=True)
    gi=dif.groupby(['variant','contrast']).mean(numeric_only=True).reset_index()
    write(gi,'refit_differences.tsv')
    for m in ['core_adult','mid_adult','outer_adult','core_CAC','mid_CAC','outer_CAC']:
        print(m)
        print(gi.pivot(index='variant',columns='contrast',values=m).round(3))
    q=dif.query("variant=='original'").groupby(['rot','contrast']).mean(numeric_only=True)
    write(q.reset_index(),'holdout_by_rotation.tsv')
    props=q.groupby('contrast').agg({i:['min','max',lambda x:sum(x>0)] for i in ['core_adult','mid_adult','outer_adult','mid_ub','mid_ac']})
    print(props.round(3).to_string())
if __name__=='__main__':main()
