# investigations/state_mixture/code/model.py
"""Read panel data, preserve selection/reference separation and specify linear state dictionaries."""
from dataclasses import dataclass, replace
from functools import lru_cache
from common import *
from effects import stat, CRIT, DF
from scipy.stats import t

PRIMARY = ['R_gain','R_below','G_both','G_neither','L_acloss','L_rest','G_all','L_all']
OTHER_GROUPS = ['GD_both','GD_neither','LD_acloss','LD_rest','RD_gain','RD_below','L_both']
MARKERS = {
    'all':['specific','bright','pair','similar'],
    'distal':['distal'],
    'specific':['specific'],
    'bright':['bright'],
    'pair':['pair'],
    'no_similar':['specific','bright','pair'],
    'published':['published']
}
PAIR_TARGETS = [('R_gain','R_below'),('G_both','G_neither'),('L_acloss','L_rest'),
                ('G_all','L_all'),('G_both','L_acloss')]
HELDOUT = {'F':'M','M':'F','both':'both'}
FINE_BASE = ['P14diff','P14mat',GC]


def class_names(name):
    groups = STATES.copy()
    if name in ['fine','fine_bg']:
        groups = [v for v in groups if v not in FINE_BASE]+[q+'Q'+str(j) for q in FINE_BASE for j in range(1,5)]
    elif name=='mature':
        groups = [GC,*OTHER]
    elif name=='granule':
        groups = [GC,*EARLIER]
    elif name=='no_rare':
        groups = [v for v in groups if v not in ['IntEarly','Purkinje']]
    else:
        assert name in ['states','states_bg']
    if name.endswith('_bg'):
        groups = [*groups,'uniform']
    return groups


def state_mask(classes,key):
    short = [x.split('Q')[0] for x in classes]
    which = {'earlier':EARLIER,'P14':['P14diff','P14mat'],'early':EARLIER[:6],
             'other':OTHER,'granule':[GC,*EARLIER]}
    use = which.get(key,[key])
    return np.isin(short,use).astype(float)


@dataclass(frozen=True)
class Spec:
    mode: str = 'main'
    assay: str = 'end'
    split: str = '11'
    train: str = 'F'
    reference: str = 'M'
    classes: str = 'states'
    markers: str = 'all'


@lru_cache(None)
def read_values():
    n = readtab(OUT/'normal.tsv.gz',dtype={'split':str}).assign(uniform=1.)
    o = readtab(OUT/'libraries.tsv.gz')
    meta = readtab(OUT/'effects.tsv.gz',dtype={'split':str})
    reference = {}
    for sex,v in n.groupby('ref'):
        u = v.set_index('panel_id')
        assert np.array_equal(u.index,np.arange(len(u)))
        reference[sex] = u
    bulk = {}
    for assay,v in o.groupby('assay'):
        u = v.set_index('panel_id')
        assert np.array_equal(u.index,np.arange(len(u)))
        y = u[NAMES].to_numpy(dtype=float)/u.number.to_numpy()[:,None]
        val = y/y[u.denom.to_numpy(dtype=int)]
        measured = meta[meta.assay==assay].sort_values('panel_id')
        np.testing.assert_allclose(stat(np.log2(val),exact=False)['effect'],measured.effect,atol=1.e-9)
        bulk[assay]=val
    return reference,bulk


def stats_from_mean(v):
    # Arithmetic means correspond to the average of the normalized mixtures. Linearize the
    # log₂ ratio of means to estimate sampling error with a collection intercept (9 residual df).
    assert v.shape[1]==12 and np.all(v>0)
    means = np.column_stack([v[:,g].mean(1) for g in [~BULK,BULK]])
    ref = means[:,BULK.astype(int)]
    z = np.log2(ref)+(v/ref-1.)/np.log(2.)
    q = stat(z,exact=False)
    np.testing.assert_allclose(q['effect'],np.log2(means[:,1]/means[:,0]),atol=1e-10)
    # The linearized collection contrasts are not the individual collection ratios.
    for j,tag in enumerate(['march','july']):
        q[tag]=np.log2(v[:,(BATCH==j)&BULK].mean(1)/v[:,(BATCH==j)&~BULK].mean(1))
    q['base']=means[:,0]
    q['case']=means[:,1]
    return pd.DataFrame(q)


def records(spec):
    n,b = read_values()
    x = n[spec.reference]
    use = x['mode'].eq(spec.mode)
    train = 'fixed' if spec.markers=='published' else spec.train
    marker = x.kind.isin(MARKERS[spec.markers]) & x.arm.eq(train)
    test = x.kind.eq('target') & x.split.eq(spec.split)
    rows = x[use&(marker|test)].copy()
    keys = np.where(rows.kind.eq('target'),rows.name,rows.kind+'/'+rows.name)
    vals = b[spec.assay][rows.index]
    labels = rows.reset_index().assign(key=keys)
    d = pd.concat([labels,stats_from_mean(vals)],axis=1).set_index('key')
    assert set(PRIMARY+OTHER_GROUPS)<=set(d.index) and d.index.is_unique
    assert (d.loc[~d.kind.eq('target'), 'arm']==train).all()
    return d, vals


def uncertainty(u,rule):
    if rule=='point':return np.zeros(len(u))
    if rule=='marginal':return u.se.to_numpy()*CRIT
    if rule=='simultaneous':
        # Approximate, conditional on numerator selection in the normal reference.
        return u.se.to_numpy()*t.ppf(1-.025/len(u),DF)
    raise ValueError(rule)


def expected(R,ctrl,mut):
    a = R@ctrl
    b = R@mut
    assert (a>0).all() and (b>0).all()
    return np.log2(b/a)
