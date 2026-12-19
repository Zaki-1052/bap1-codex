# investigations/state_mixture/code/heldout.py
"""Bound all possible balanced-panel effects in a separate normal ATAC library."""
from feasible import *
from bounds import arithmetic_pseudovalues
from weighting import single_collection
from functools import lru_cache


def span(p,q,labeled,floor):
    """Extrema occur at vertices of a simplex cut by a minimum group fraction.

    The labeled fraction is >= floor. The vertices are pure labeled states and
    combinations floor*i+(1-floor)*j with labeled i and unlabeled j. Taking all
    j includes these vertices and adds harmless interior points.
    """
    assert p.min()>0 and q.min()>0 and labeled.any()
    a = floor*p[labeled,None]+(1-floor)*p[None,:]
    b = floor*q[labeled,None]+(1-floor)*q[None,:]
    return np.ptp(np.log2(a/b))


def floor_limit(p,q,group,required):
    if span(p,q,group,0.)<required:
        return np.nan
    if span(p,q,group,1.)>=required:
        return 1.
    lo,hi = 0.,1.
    while hi-lo>1.e-5:
        center = (lo+hi)*.5
        if span(p,q,group,center)<required:
            hi=center
        else:
            lo=center
    return hi


def endpoints(y,scope):
    if scope=='all':
        z = arithmetic_pseudovalues(y)
        return stat(z[0]-z[1],exact=False)
    j = ['March','July'].index(scope)
    z = np.empty_like(y)
    for condition in [False,True]:
        use = (BATCH==j)&(BULK==condition)
        mu = y[:,use].mean(1,keepdims=True)
        z[:,BULK==condition] = np.log2(mu)+(y[:,BULK==condition]/mu-1.)/np.log(2.)
    return single_collection(z[0]-z[1],scope)


@lru_cache(None)
def marker_model(arm,scope,classes):
    spec = Spec(train=arm,reference=HELDOUT[arm])
    d,v = records(spec)
    rows = d.kind.ne('target')
    marker = d[rows].copy()
    if scope=='all':
        return System(marker,list(classes),base='free',rule='simultaneous')
    k = ['March','July'].index(scope)
    c,m = [v[rows][:,(BATCH==k)&(BULK==cond)] for cond in [False,True]]
    mc,mm = c.mean(1),m.mean(1)
    marker['effect'] = np.log2(mm/mc)
    marker['se'] = np.sqrt((c.var(1,ddof=1)/mc**2 + m.var(1,ddof=1)/mm**2)/3.)/np.log(2.)
    fit = System(marker,list(classes),base='free',rule='point')
    fit.u = marker.se.to_numpy()*t.ppf(1-.025/len(marker),4)
    return fit


def conditional(fit,p,q,err):
    """Conservative bound. Each group may use a different optimizing feasible pair."""
    if fit.sample(err) is None:
        return dict(feasible=False)
    a = fit.coefficients(err)
    limits = {}
    for key,f,g in [('ctrl',np.r_[p,fit.z],np.r_[q,fit.z]),('mut',np.r_[fit.z,p],np.r_[fit.z,q])]:
        for end,sign in [('hi',True),('lo',False)]:
            x = lp(a,f,g,maximize=sign)
            fit.check(x,err)
            limits[key+'_'+end] = np.log2(f@x/(g@x))
    return dict(feasible=True,pred_min=limits['mut_lo']-limits['ctrl_hi'],
                pred_max=limits['mut_hi']-limits['ctrl_lo'],**limits)


def run():
    validate()
    out = []
    conditional_limits = []
    for series in ['reference','control']:
        tab = readtab(OUT/f'match_{series}.tsv.gz')
        tested = tab.query("assay=='end' and train!='both' and "
             "((group in ['R_gain','R_below','G_both','L_acloss'] and comparison=='anchor') or "
             "(comparison!='anchor'))")
        profiles = readtab(OUT/f'match_{series}_profiles.tsv.gz')
        libraries = readtab(OUT/f'match_{series}_libraries.tsv.gz')
        for item in tested.itertuples():
            u = profiles[(profiles.fit_id==item.fit_id)&profiles.role.eq('test')].set_index('state')
            assert u.ref.eq(item.test).all() and item.train!=item.test
            u.loc['uniform',['a','b']] = 1.
            y = libraries[(libraries.fit_id==item.fit_id)&libraries.assay.eq('end')].set_index('side')
            values = y.loc[['a','b'],NAMES].to_numpy()
            delta = endpoints(values,item.bulk_test)
            k = item.fit_id
            base = dict(fit_id=k,group=item.group,comparison=item.comparison,
                       train=item.train,normal_test=item.test,bulk_test=item.bulk_test,
                       effect=item.effect,lo=item.lo,hi=item.hi,
                       arithmetic=delta['effect'],arithmetic_lo=delta['lo'],arithmetic_hi=delta['hi'])
            for key in ['states','fine_bg']:
                classes = class_names(key)
                p,q = u.loc[classes,['a','b']].to_numpy().T
                model = marker_model(item.train,item.bulk_test,tuple(classes))
                for slack in [0.,.15]:
                    conditional_limits.append(dict(**base,classes=key,slack=slack,
                            **conditional(model,p,q,slack)))
                for label in [GC,'granule']:
                    which = state_mask(classes,label).astype(bool)
                    point = abs(item.effect)
                    margin = max(0.,item.lo,-item.hi)
                    summary = dict(**base,classes=key,required_group=label,needed=point,
                        needed_interval=margin,span_all=span(p,q,which,0.),
                        span_pure=span(p,q,which,1.),span_half=span(p,q,which,.5),
                        span_70=span(p,q,which,.7),
                        max_floor=floor_limit(p,q,which,point),
                        max_floor_interval=floor_limit(p,q,which,margin),
                        low_class=classes[np.argmin(p/q)],high_class=classes[np.argmax(p/q)])
                    out.append(summary)
                    if key=='states' and label==GC:
                        np.testing.assert_allclose(item.test_max_70,summary['span_70'],atol=1.e-8)
                    if key=='states' and label=='granule':
                        np.testing.assert_allclose(item.test_max_granule,summary['span_pure'],atol=1.e-8)
    tab = pd.DataFrame(out)
    envelope = pd.DataFrame(conditional_limits)
    write(tab,'matched_range.tsv')
    write(envelope,'matched_marker_limits.tsv')
    print(tab.query("classes=='states' and required_group=='granule' and comparison!='anchor' and "
                    "group in ['L_acloss','G_both','R_gain']")[[
           'fit_id','group','effect','lo','hi','span_all','span_pure','span_half',
           'max_floor','max_floor_interval','low_class','high_class']].round(3).to_string(index=False))
    print(envelope.query("classes=='states' and slack==.15 and comparison!='anchor' and "
                    "group in ['L_acloss','G_both','R_gain']")[[
           'fit_id','group','arithmetic','arithmetic_lo','arithmetic_hi','pred_min','pred_max'
         ]].round(3).to_string(index=False))


if __name__=='__main__':
    run()
