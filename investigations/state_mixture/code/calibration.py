# investigations/state_mixture/code/calibration.py
"""Sharp label reassignment, residualized noise and known shifts in the reference experiment."""
from paired_lp import *
from effects import PAIRINGS
from exchanges import start
from bounds import arithmetic_pseudovalues

SEED = 725711
N_SYNTHETIC = 80
SHIFTS = [('P14diff',.05),('P14diff',.20),('P14mat',.05),('P14mat',.20),
          ('P07diff',.05),('P07pro',.05),('Oligo',.05),('Purkinje',.02),('pooled',.10)]


def arrangements():
    idx = np.empty((len(PAIRINGS),12),int)
    for k,yes in enumerate(PAIRINGS):
        chosen = np.isin(np.arange(12),yes)
        for condition in [False,True]:
            for group in [0,1]:
                here = (BULK==condition)&(BATCH==group)
                idx[k,here] = np.flatnonzero((chosen==condition)&(BATCH==group))
    np.testing.assert_array_equal(np.sort(idx,axis=1),np.tile(np.arange(12),(400,1)))
    return idx


def residuals(y):
    # Multiplicative deviations within the four observed genotype-by-collection cells.
    # Used solely to introduce correlated, study-specific variation across marker panels.
    noise = y.copy()
    for g in [False,True]:
        for b in [0,1]:
            ids=(BULK==g)&(BATCH==b)
            noise[:,ids] /= y[:,ids].mean(1,keepdims=True)
    np.testing.assert_allclose(noise.mean(1),1.)
    return noise


def truth(spec,keys):
    t = replace(spec,reference=spec.train)
    raw,_,labels = raw_data(t,STATES)
    assert labels==keys[:len(raw)]
    p = readtab(OUT/'match_reference_profiles.tsv.gz').query("role=='fit'")
    x = readtab(OUT/'match_reference.tsv.gz').query("assay=='end' and classes=='states' and context=='reference'")
    matched = []
    for a,b in PAIR_TARGETS[:3]:
        fit_id = x[(x.train==spec.train)&(x['group']==a)&(x.comparison==b)].fit_id.item()
        z = p[p.fit_id==fit_id].set_index('state')
        assert z.ref.eq(spec.train).all()
        matched.extend(z.loc[STATES,['a','b']].to_numpy().T)
    assert len(raw)+len(matched)==len(keys)
    return np.vstack([raw,np.stack(matched)])


def target_weights(key,shift):
    c = start('mixed')
    m = c.copy()
    if key=='pooled':
        m[9:] += shift*c[9:]/c[9:].sum()
    elif key!='none':
        m[STATES.index(key)] += shift
    else:
        assert shift==0.
    m[0] -= shift
    assert np.isclose(m.sum(),1) and m.min()>=0 and c[0]>=.7
    return c,m


def run():
    tic = monotonic()
    validate()
    arrangements_all = arrangements()
    rows,limits = [],[]
    selected = np.sort(np.random.default_rng(SEED).choice(400,N_SYNTHETIC,replace=False))
    for arm in ['F','M']:
        spec = Spec(train=arm,reference=HELDOUT[arm])
        r,y,keys = data(spec,STATES)
        q = truth(spec,keys)
        u = residuals(y)
        pairs = dict(scenarios(spec))['all']
        ia = [keys.index(a) for a,b in pairs]
        ib = [keys.index(b) for a,b in pairs]
        p = product_rows(r,ia,ib)
        den = product_rows(r,ib,ia)
        crit = t.ppf(1.-.025/len(pairs),DF)
        priors = {name:lifted_prior(STATES,name)[0] for name in ['free','dominant']}
        for key,shift in [('actual',0.),('none',0.),*SHIFTS]:
            ids = np.arange(400) if key in ['actual','none'] else selected
            condition = 'none' if key=='actual' else key
            ctrl,mut = target_weights(condition,shift)
            weight = np.outer(mut,ctrl).ravel()
            predicted = np.log2((p@weight)/(den@weight))
            programs = expected(q,ctrl,mut)
            observed = programs[ia]-programs[ib]
            for j,(a,b) in enumerate(pairs):
                limits.append(dict(train=arm,ref=spec.reference,condition=key,shift=shift,
                          a=a,b=b,true_signal=observed[j],model_signal=predicted[j]))
            target = np.column_stack([q@ctrl,q@mut])[:,BULK.astype(int)]
            failures = 0
            for perm in ids:
                order = arrangements_all[perm]
                sim = y[:,order] if key=='actual' else u[:,order]*target
                z = arithmetic_pseudovalues(sim)
                inference = stat(z[ia]-z[ib],exact=False)
                change = inference['effect']
                halfwidth = crit*inference['se']
                gap = np.abs(change-predicted)-halfwidth
                same = np.abs(change-observed)-halfwidth
                bad = int(np.sum(gap>0.))
                accept = {}
                for name,prior in priors.items():
                    if bad==0:
                        ok=True
                    else:
                        a = inequalities(p,den,change,halfwidth,0.,prior)
                        ok = feasible(a) is not None
                    accept[name] = ok
                assert accept['free'] or not accept['dominant']
                failures += int(not accept['free'])
                actual = bool(np.array_equal(order,np.arange(12)))
                rows.append(dict(train=arm,ref=spec.reference,condition=key,shift=shift,permutation=int(perm),
                                 actual_order=actual,exact_weight_misses=bad,same_reference_misses=int(np.sum(same>0.)),
                                 largest=gap.max(),largest_identical=same.max(),**accept))
            print(arm,key,shift,'permutations',len(ids),'free failures',failures,
                  'elapsed',round(monotonic()-tic,1),flush=True)
    tab = pd.DataFrame(rows)
    write(tab,'ratio_calibration.tsv.gz')
    write(pd.DataFrame(limits),'ratio_synthetic.tsv.gz')
    summary = tab.groupby(['train','ref','condition','shift']).agg(n=('condition','size'),
            any_true_miss=('exact_weight_misses',lambda v:int((v>0).sum())),
            any_identical_miss=('same_reference_misses',lambda v:int((v>0).sum())),
            free_reject=('free',lambda v:int((~v).sum())),
            dominant_reject=('dominant',lambda v:int((~v).sum()))).reset_index()
    write(summary,'ratio_calibration_counts.tsv')
    actual = tab[tab.condition.eq('actual') & tab.actual_order]
    assert len(actual)==2 and not actual.free.any() and not actual.dominant.any()
    print(summary.to_string(index=False))


if __name__=='__main__':
    run()
