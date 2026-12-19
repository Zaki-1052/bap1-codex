# investigations/state_mixture/code/crossed.py
"""A balanced four-group comparison of two DNA histories and two chromatin responses."""
from common import *
from panels import read_panels,eligible
from opposite import groups,separate
from weighting import derive,transform,profile_limits,GRANULE,single_collection
from model import HELDOUT
from effects import stat,chromosome_jackknife
from scipy.special import logsumexp
from scipy.optimize import minimize

ORDER = ['GB','GA','LB','LA']
CONTRAST = {
    'GB_vs_GA':[1,-1,0,0],
    'LB_vs_LA':[0,0,1,-1],
    'GB_vs_LB':[1,0,-1,0],
    'GA_vs_LA':[0,1,0,-1],
    'LB_vs_GA':[0,-1,1,0],
    'GB_vs_LA':[1,0,0,-1],
    'histone_mean':[.5,-.5,.5,-.5],
    'history_mean':[.5,.5,-.5,-.5],
    'interaction':[1,-1,-1,1]
}
V = np.array(list(CONTRAST.values()))
assert np.allclose(V.sum(1),0.)


def multiclass(features,groups):
    """Tilt all four empirical distributions to the same means, using a soft ridge."""
    design = transform(features)
    split = np.split(design,np.cumsum([len(g) for g in groups])[:-1])
    width = design.shape[1]
    def fitted(x):
        free = x.reshape(3,width)
        parameters = np.vstack([free,-free.sum(0)])
        gradient = []
        score = 0.
        weights=[]
        for value,y in zip(parameters,split):
            s = y@value
            constant = logsumexp(s)
            w = np.exp(s-constant)
            weights.append(w)
            score += constant-np.log(len(y))+.5e-5*(value@value)
            gradient.append(w@y+1.e-5*value)
        derivative = np.stack(gradient)
        return score,(derivative[:3]-derivative[3]).ravel(),weights
    def fun(x):
        value,g,_ = fitted(x)
        return value,g
    fit = minimize(fun,np.zeros(3*width),jac=True,method='L-BFGS-B',
                   options={'maxiter':4000,'gtol':1.e-8,'ftol':1.e-14,'maxls':50})
    if not fit.success or np.max(np.abs(fit.jac))>1.e-4:
        raise ArithmeticError((fit.message,fit.nit,fit.jac))
    w = fitted(fit.x)[2]
    gap = np.ptp(np.stack([a@b for a,b in zip(w,split)]),axis=0).max()
    assert all(np.isclose(q.sum(),1.) for q in w)
    return w,gap


def scenarios():
    for code in ['11','22']:
        for distal in [False,True]:
            yield code,distal,'none','both','none','all'
            for arm in ['F','M','both']:
                yield code,distal,'states',arm,'none','all'
    for arm in ['F','M','both']:
        yield '11',False,'granule',arm,'none','all'
        yield '11',False,'context',arm,'none','all'
        for old,test in [('March','July'),('July','March')]:
            yield '11',False,'control',arm,old,test


def calculate(x,ids,weights,counts,scope):
    obs = np.stack([w@counts[i] for i,w in zip(ids,weights)])
    if obs.min()<=0:raise ArithmeticError('Zero weighted count')
    y = V@np.log2(obs)
    def infer(q):
        return stat(q) if scope=='all' else single_collection(q,scope)
    drops = []
    for c in AUTO:
        mask = x.chrom.ne(c).to_numpy()
        z = []
        for i,w in zip(ids,weights):
            ok = mask[i]
            if w[ok].sum()<1.e-9:
                return None,obs
            z.append((w[ok]@counts[i[ok]])/w[ok].sum())
        if np.min(z)<=0:return None,obs
        d = V@np.log2(np.stack(z))
        drops.append([infer(row)['effect'] for row in d])
    result=[]
    for k,label in enumerate(CONTRAST):
        values = infer(y[k])
        deletion = chromosome_jackknife(values['effect'],np.array(drops)[:,k])
        result.append(dict(contrast=label,**values,**deletion))
    return result,obs


def bounds(profiles,ids,weights,role):
    g = np.stack([w@profiles.iloc[i].to_numpy() for i,w in zip(ids,weights)])
    old = pd.DataFrame(g,columns=STATES,index=ORDER)
    detail = []
    for name,ix in list(CONTRAST.items())[:6]:
        a,b = [ORDER[ix.index(value)] for value in [1,-1]]
        result = dict(contrast=name,role=role)
        for scope,state in [('all',STATES),('granule',GRANULE)]:
            result['span_'+scope]=profile_limits(old.loc[a,state],old.loc[b,state],state)
        result['span70']=profile_limits(old.loc[a],old.loc[b],STATES,.7)
        detail.append(result)
    return old.rename_axis('group').reset_index().assign(role=role),pd.DataFrame(detail)


def main():
    x=positions()
    p=read_panels()
    _,anchor=eligible(x,'main')
    raw = bulk_counts()
    ext = {q:normal_counts(x,q) for q in HELDOUT}
    profiles,relative,tech,controls = derive(ext,x,anchor,raw)
    summary,retained,ref_tables,span,lib,targets = [],[],[],[],[],[]
    for code,distal,method,arm,old,test in scenarios():
        view = HELDOUT[arm]
        key = 'cross_'+str(len(summary)+1)
        meta = dict(fit_id=key,split=code,distal=distal,method=method,train=arm,
                    normal_test=view,control_train=old,bulk_test=test)
        original=groups(p,'main',code,distal)
        data=separate(original)
        ids=[data[k] for k in ORDER]
        joined=np.concatenate(ids)
        assert len(joined)==len(np.unique(joined))
        profile=profiles[arm]
        if method=='none':
            weights=[np.ones(len(i))/len(i) for i in ids]
            gap=np.nan
        else:
            feats=[profile.iloc[joined][GRANULE if method=='granule' else STATES].to_numpy()]
            if method in ['context','control']:
                feats.extend([tech.iloc[joined].to_numpy(),np.log(profile[GC].to_numpy()[joined]+.25)])
            if method=='control':
                v=controls[old][joined]
                feats.extend([v,np.log(v+.25)])
            weights,gap=multiclass(np.column_stack(feats),ids)
        sizes=[1./(w@w) for w in weights]
        max_w=max(w.max() for w in weights)
        adequate = min(sizes)>=15 and max_w<=.15 and (method=='none' or gap<.03)
        check,signal=calculate(x,ids,weights,relative,test)
        if check is None:
            adequate=False
        status = dict(**meta,min_ess=min(sizes),largest=max_w,gap=gap,adequate=adequate,
                      complete=check is not None)
        summary.append(status)
        print(key,code,distal,method,arm,old,np.round(sizes,1),round(max_w,3),adequate,flush=True)
        for k,(i,w) in enumerate(zip(ids,weights)):
            group = ORDER[k]
            retained.append(dict(fit_id=key,group=group,n=len(i),before=len(original[group]),
                       ess=sizes[k],max_weight=w.max(),ids=i,weights=w))
            lib.append(dict(fit_id=key,group=group,**dict(zip(NAMES,signal[k]))))
        if check is not None:
            targets.extend([{**status,**h} for h in check])
        for role,which in [('fit',arm),('test',view)]:
            ext,lim=bounds(profiles[which],ids,weights,role)
            ref_tables.append(ext.assign(fit_id=key))
            span.append(lim.assign(fit_id=key))
    support=pd.DataFrame(retained)
    write(pd.DataFrame(summary),'crossed_fits.tsv')
    write(support.drop(columns=['ids','weights']),'crossed_support.tsv')
    save(support,OUT/'crossed_weights.parquet')
    write(pd.concat(ref_tables),'crossed_normal.tsv.gz')
    write(pd.concat(span),'crossed_ranges.tsv')
    write(pd.DataFrame(lib),'crossed_libraries.tsv')
    results=pd.DataFrame(targets)
    write(results,'crossed.tsv.gz')
    print(results.query("split=='11' and not distal and method in ['none','states','control']").pivot(
               index=['method','train','bulk_test'],columns='contrast',values='effect').round(3).to_string())


if __name__=='__main__':
    main()
