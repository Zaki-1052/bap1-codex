# investigations/state_mixture/code/paired_lp.py
"""A joint, within-pair ratio test using a relaxation of the matrix m times c transpose."""
from argparse import ArgumentParser
from itertools import combinations
from time import monotonic
from feasible import *
from bounds import arithmetic_pseudovalues
from panels import STATE_PAIRS


def markers():
    # These 47 comparisons are independent of the candidate target measurements.
    # They can use the same marker loci more than once.
    pairs = [(f'pair/{a}_vs_{b}',f'pair/{b}_vs_{a}') for a,b in STATE_PAIRS]
    for prefix in ['specific/','bright/']:
        pairs.extend([(prefix+s,prefix+GC) for s in STATES[1:]])
    pairs.extend([('similar/G'+str(i),'similar/G2') for i in [0,1,3]])
    assert len(pairs)==47
    return pairs


def raw_data(spec,classes):
    d,y = records(spec)
    return d[classes].to_numpy(),y,d.index.tolist()


def weighted_data(spec,classes):
    # Selection from the opposite atlas library. No control or mutant bulk values were used.
    x = readtab(OUT/'match_reference.tsv.gz')
    x = x.query("context=='reference' and classes=='states' and assay=='end'")
    p = readtab(OUT/'match_reference_profiles.tsv.gz').query("role=='test'")
    s = readtab(OUT/'match_reference_libraries.tsv.gz').query("assay=='end'")
    p['uniform'] = 1.
    profiles,observed,keys = [],[],[]
    for g,h in PAIR_TARGETS[:3]:
        fit = x[(x['group']==g)&(x.comparison==h)&(x.train==spec.train)].fit_id.item()
        est = p[p.fit_id==fit].set_index('state')
        est.loc['uniform',['a','b']] = 1.
        u = s[s.fit_id==fit].set_index('side')
        for label,key in [('a',g),('b',h)]:
            profiles.append(est.loc[classes,label].to_numpy(float))
            observed.append(u.loc[label,NAMES].to_numpy(float))
            keys.append('matched/'+key)
    return np.stack(profiles),np.stack(observed),keys


def data(spec,classes):
    r,y,keys = raw_data(spec,classes)
    if spec.mode=='main' and spec.split=='11' and spec.assay=='end':
        rw,yw,wkeys = weighted_data(spec,classes)
        r,y,keys = np.vstack([r,rw]),np.vstack([y,yw]),keys+wkeys
    assert np.isfinite(r).all() and (r>0).all()
    return r,y,keys


def scenarios(spec):
    raw = PAIR_TARGETS[:3]
    yield 'three',raw
    yield 'fifteen',list(combinations(PRIMARY[:6],2))
    yield 'joint',raw+markers()
    if spec.mode=='main' and spec.split=='11' and spec.assay=='end':
        matched = [('matched/'+a,'matched/'+b) for a,b in raw]
        yield 'markers',markers()
        yield 'matched',matched
        yield 'matched_age',matched[1:]
        yield 'all',raw+matched+markers()


def product_rows(r,ia,ib):
    return np.stack([np.outer(r[i],r[j]).ravel() for i,j in zip(ia,ib)])


def identity_check(r,ia,ib,p,q):
    n = r.shape[1]
    c = np.arange(1,n+1,dtype=float)
    m = c[::-1].copy()
    c,m = c/c.sum(),m/m.sum()
    matrix = np.outer(m,c).ravel()
    direct = expected(r,c,m)
    np.testing.assert_allclose(np.log2((p@matrix)/(q@matrix)),direct[ia]-direct[ib],atol=1.e-12)


def lifted_prior(classes,origin):
    n = len(classes)
    gc = state_mask(classes,'granule')
    mature = state_mask(classes,GC)
    young = state_mask(classes,'earlier')
    constraints = []
    labels = []
    eye = np.eye(n)
    if origin=='free':
        return np.zeros((0,n*n)),labels
    if origin=='majority':
        for j in range(n):
            constraints.extend([np.outer(eye[j],.5-gc).ravel(),np.outer(.5-gc,eye[j]).ravel()])
            labels.extend(['ctrl_granule_given_'+classes[j],'mut_granule_given_'+classes[j]])
    elif origin=='dominant':
        for j in range(n):
            constraints.extend([np.outer(eye[j],.7-mature).ravel(),np.outer(eye[j],young-.02).ravel()])
            labels.extend(['ctrl_mature_given_'+classes[j],'ctrl_early_given_'+classes[j]])
    else:
        raise ValueError(origin)
    return np.stack(constraints),labels


def problem(r,y,keys,pairs):
    ia = [keys.index(a) for a,b in pairs]
    ib = [keys.index(b) for a,b in pairs]
    z = arithmetic_pseudovalues(y)
    estimates = stat(z[ia]-z[ib],exact=False)
    p,q = product_rows(r,ia,ib),product_rows(r,ib,ia)
    identity_check(r,ia,ib,p,q)
    labels = [a+'__'+b for a,b in pairs]
    return p,q,estimates,labels


def inequalities(p,q,d,v,extra,prior):
    div = np.maximum(p.max(1),q.max(1))
    # One common denominator per inequality row conditions the LP without changing its signs.
    low = np.exp2(d-v-extra)[:,None]
    high = np.exp2(d+v+extra)[:,None]
    return np.r_[(p-high*q)/div[:,None],(low*q-p)/div[:,None],prior]


def feasible(a):
    x = lp(a,np.zeros(a.shape[1]),np.ones(a.shape[1]),allow_empty=True)
    if x is not None:
        assert (a@x).max()<TOL
    return x


def prove(a):
    """A nonnegative sum of required inequalities is positive at every class pair.

    Each original constraint requires a@Z<=0. A certificate has w>=0, sum(w)=1
    and strictly positive w@a, impossible for any nonnegative Z summing to one.
    """
    f = np.r_[np.zeros(len(a)),1.]
    norm = np.r_[np.ones(len(a)),0.]
    v = lp(np.c_[-a.T,np.ones(a.shape[1])],f,norm)
    w = np.maximum(0.,v[:-1])
    w = w/w.sum()
    gap = (w@a).min()
    assert gap>1.e-9,('Uncertified bound',gap)
    return w,gap


def solve(r,y,keys,pairs,classes,origin,rule):
    p,q,obs,labels = problem(r,y,keys,pairs)
    prior,terms = lifted_prior(classes,origin)
    labels_full = ['upper '+key for key in labels]+['lower '+key for key in labels]+terms
    d = obs['effect']
    uncertainty = obs['se']*t.ppf(1.-.025/(len(pairs) if rule=='simultaneous' else 1),DF)
    def restrictions(pad):
        return inequalities(p,q,d,uncertainty,pad,prior)
    z = feasible(restrictions(0.))
    valid = z is not None
    positive_weights = []
    # Upper endpoint is a feasible error and lower endpoint is infeasible when positive.
    low,high,margin = 0.,0.,0.
    if not valid:
        w,margin = prove(restrictions(0.))
        positive_weights = [dict(term=label,weight=value) for label,value in zip(labels_full,w) if value>0.]
        high = float(np.abs(d).max())+.005
        z = feasible(restrictions(high))
        assert z is not None
        while high-low>.0005:
            mid = .5*(high+low)
            new = feasible(restrictions(mid))
            if new is None:
                low=mid
            else:
                high,z=mid,new
        if low>0.001:
            # Independently verify a bound within 0.001 of the optimum.
            _,_=prove(restrictions(low-.0005))
    ratios = np.log2((p@z)/(q@z))
    discrepancy = np.abs(ratios-d)-uncertainty
    assert np.max(discrepancy)<=high+.001
    zz = z.reshape(len(classes),len(classes))
    rank = np.linalg.matrix_rank(zz,tol=1.e-7)
    # Marginals of an outer-set solution need not be a feasible mixture pair.
    projected = expected(r,zz.sum(0),zz.sum(1))
    actual = np.array([projected[keys.index(a)]-projected[keys.index(b)] for a,b in pairs])
    formula = pd.DataFrame(dict(name=labels,effect=d,se=obs['se'],allowed=uncertainty,
                      outer_prediction=ratios,marginal_prediction=actual))
    active = [dict(case=classes[i],control=classes[j],value=zz[i,j])
              for i,j in zip(*np.where(zz>1.e-12))]
    summary = dict(compatible_outer=valid,n_ratios=len(pairs),n_states=len(classes),extra_lo=low,extra_hi=high,
                   rank=rank,certificate_margin=margin,
                   error_of_marginal_pair=np.max(np.abs(actual-d)-uncertainty))
    return summary,positive_weights,formula,active


def variants(series):
    for arm in ['F','M']:
        spec = Spec(train=arm,reference=HELDOUT[arm])
        if series=='primary':
            for state in ['states','fine_bg']:
                for origin in ['free','majority','dominant']:
                    for rule in ['simultaneous','marginal']:
                        yield replace(spec,classes=state),origin,rule
        elif series=='sensitivity':
            for variant in [replace(spec,split='22'),replace(spec,mode='wide'),replace(spec,mode='buffer'),
                            replace(spec,mode='partial'),replace(spec,assay='end_dup'),replace(spec,assay='mid')]:
                for origin in ['free','dominant']:
                    yield variant,origin,'simultaneous'


def main(series):
    validate()
    tic = monotonic()
    rows,duals,history,states = [],[],[],[]
    for spec,origin,rule in variants(series):
        classes = class_names(spec.classes)
        r,y,keys = data(spec,classes)
        for name,pairs in scenarios(spec):
            meta = dict(train=spec.train,reference=spec.reference,mode=spec.mode,split=spec.split,
                        assay=spec.assay,classes=spec.classes,origin=origin,rule=rule,scope=name)
            summary,cert,table,assignment = solve(r,y,keys,pairs,classes,origin,rule)
            rows.append({**meta,**summary})
            duals.extend([{**meta,**r} for r in cert])
            history.append(table.assign(**meta))
            states.extend([{**meta,**r} for r in assignment])
            print(*meta.values(),'extra',round(summary['extra_hi'],4),'elapsed',round(monotonic()-tic,1),flush=True)
    write(pd.DataFrame(rows),f'paired_{series}.tsv')
    write(pd.DataFrame(duals),f'paired_{series}_proof.tsv.gz')
    write(pd.concat(history,ignore_index=True),f'paired_{series}_observations.tsv.gz')
    write(pd.DataFrame(states),f'paired_{series}_outer.tsv.gz')


if __name__=='__main__':
    parser = ArgumentParser()
    parser.add_argument('series',choices=['primary','sensitivity'])
    main(parser.parse_args().series)
