# investigations/state_mixture/code/bounds.py
"""Marker-only feasible sets, target prediction bounds, and illustrative weight limits."""
from feasible import *
from dataclasses import asdict
from argparse import ArgumentParser
from time import monotonic

POINTS = [('marginal',.05),('simultaneous',0.),('simultaneous',.15),('simultaneous',.30)]
ALL_PAIRS = PAIR_TARGETS[:3]+[('GD_both','GD_neither'),('LD_acloss','LD_rest'),('RD_gain','RD_below')]


def witness(x,classes,metadata,task,target,bound):
    c,m = np.split(x,2)
    scale = m.sum()/c.sum()
    desc = dict(**metadata,task=task,target=target,bound=bound,scale=scale)
    ans = []
    for n,a,b in zip(classes,c/c.sum(),m/m.sum()):
        if a or b:
            ans.append(dict(**desc,state=n,ctrl=a,mut=b))
    return ans


def arithmetic_pseudovalues(v):
    means = np.column_stack([v[:,g].mean(1) for g in [~BULK,BULK]])
    den = means[:,BULK.astype(int)]
    return np.log2(den)+(v/den-1.)/np.log(2.)


def direct_bounds(d,v,classes,model,err,meta,witnesses,pairs,tol):
    a = model.coefficients(err)
    z = arithmetic_pseudovalues(v)
    result = []
    for h,k in pairs:
        p,q = d.loc[[h,k],classes].to_numpy(float)
        assert min(p.min(),q.min())>0
        i,j = d.index.get_indexer([h,k])
        estimates = stat(z[i]-z[j],exact=False)
        np.testing.assert_allclose(d.loc[h,'effect']-d.loc[k,'effect'],estimates['effect'],atol=1.e-10)
        lo,attain_lo,x_lo,nlo = bound_pair(a,q,p,tol)
        hi,attain_hi,x_hi,nhi = bound_pair(a,p,q,tol)
        for x,side in [(x_lo,'min'),(x_hi,'max')]:
            model.check(x,err)
            witnesses.extend(witness(x,classes,meta,'contrast',h+'/'+k,side))
        assert -lo<=hi+TOL and (-attain_lo<=attain_hi+TOL)
        out = dict(**meta,group=h,comparison=k,effect=estimates['effect'],se=estimates['se'],
                   lo=estimates['lo'],hi=estimates['hi'],pred_min=-lo,pred_max=hi,
                   attained_min=-attain_lo,attained_max=attain_hi,n_lp=nlo+nhi,
                   residual_lower=estimates['lo']-hi,residual_upper=estimates['hi']+lo)
        result.append(out)
    return result


def shift_bounds(classes,model,err,meta,witnesses,which,tol):
    a = model.coefficients(err)
    result = []
    for key in which:
        sel = state_mask(classes,key)
        for sign in [True,False]:
            upper,val,x,n = max_shift(a,sel,positive=sign,tolerance=tol)
            model.check(x,err)
            old,new = model.unpack(x)
            shift = sel@(new/new.sum()-old/old.sum())
            np.testing.assert_allclose(shift,val if sign else -val,atol=TOL)
            bound = 'max' if sign else 'min'
            result.append(dict(**meta,group=key,bound=bound,limit=upper if sign else -upper,
                          attained=shift,ctrl=sel@old,mut=sel@new/new.sum(),n_lp=n))
            witnesses.extend(witness(x,classes,meta,'weight',key,bound))
    return result


def selection(series,arm):
    """Keep the full grid explicit, including attempts with no compatible marker mixture."""
    spec = Spec(train=arm,reference=HELDOUT[arm])
    if series=='main':
        for state,origin in [('states','free'),('states','dominant'),('fine_bg','free'),('fine_bg','dominant')]:
            for rule,eps in POINTS:
                yield replace(spec,classes=state),origin,False,rule,eps
    if series=='sensitivity':
        for split in ['22']:
            yield replace(spec,split=split),'free',False,'simultaneous',.15
        for mode in ['buffer','wide','partial','distant']:
            yield replace(spec,mode=mode),'free',False,'simultaneous',.15
        for assay in ASSAYS[1:]:
            yield replace(spec,assay=assay),'free',False,'simultaneous',.15
        for markers in ['specific','distal','bright','no_similar','pair','published']:
            yield replace(spec,markers=markers),'free',False,'simultaneous',.15
        for classes in ['mature','granule','states_bg','no_rare','fine']:
            yield replace(spec,classes=classes),'free',False,'simultaneous',.15
        for origin in ['pure','half','adult']:
            yield spec,origin,False,'simultaneous',.15
        yield spec,'free',True,'simultaneous',.15


def run(series,arm):
    start = monotonic()
    validate()
    rows,pairs,summary,shifts,witnesses = [],[],[],[],[]
    for j,(spec,base,fixed,rule,error) in enumerate(selection(series,arm)):
        meta = dict(**asdict(spec),origin=base,fixed=fixed,rule=rule,slack=error)
        print(j,meta,flush=True)
        classes = class_names(spec.classes)
        d,v = records(spec)
        marker = d[d.kind!='target']
        fit = System(marker,classes,base,fixed,rule)
        test = fit.sample(error)
        summary.append(dict(**meta,n=len(marker),feasible=test is not None))
        if test is None:
            print('incompatible markers',flush=True)
            continue
        fit.check(test,error)
        a = fit.coefficients(error)
        for target in PRIMARY+OTHER_GROUPS:
            p = d.loc[target,classes].to_numpy(dtype=float)
            row = d.loc[target]
            assert p.min()>0
            lo,x0 = optimize_ratio(a,p,False)
            hi,x1 = optimize_ratio(a,p,True)
            for bound,x in [('min',x0),('max',x1)]:
                fit.check(x,error)
                witnesses.extend(witness(x,classes,meta,'panel',target,bound))
            rows.append(dict(**meta,target=target,number=row.number,effect=row.effect,
                       lo=row.lo,hi=row.hi,se=row.se,pred_min=lo,pred_max=hi,
                       residual_lower=row.lo-hi,residual_upper=row.hi-lo))
        # The joint ratio envelope can be much tighter than the difference of two separate extrema.
        full = series=='main'
        tol = .004 if full else .012
        choose = ALL_PAIRS if full and rule=='simultaneous' and error==.15 else PAIR_TARGETS[:3]
        contrasts = direct_bounds(d,v,classes,fit,error,meta,witnesses,choose,tol)
        pairs.extend(contrasts)
        for rec in contrasts:
            print(' ',rec['group'],round(rec['effect'],3),round(rec['pred_min'],3),round(rec['pred_max'],3),
                  rec['n_lp'],flush=True)
        if full:
            groups = ['earlier','P14diff','P14mat','early','other'] if base=='dominant' else ['earlier']
            changed = shift_bounds(classes,fit,error,meta,witnesses,groups,.003)
            shifts.extend(changed)
            print(' exchange upper limits',[(x['group'],round(x['limit'],3)) for x in changed if x['bound']=='max'])
        print('elapsed',round(monotonic()-start,1),flush=True)
    for key,res in [('bounds',rows),('feasible',summary),('prediction_pairs',pairs),
                    ('shift',shifts),('witness',witnesses)]:
        if res:
            write(pd.DataFrame(res),f'{key}_{series}_{arm}.tsv.gz')


if __name__=='__main__':
    p = ArgumentParser()
    p.add_argument('series',choices=['main','sensitivity'])
    p.add_argument('arm',choices=['M','F','both'])
    args = p.parse_args()
    run(args.series,args.arm)
