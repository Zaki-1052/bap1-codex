# investigations/state_mixture/code/effects.py
"""Inference on ratios within biological ATAC libraries, with collection-specific intercepts."""
from common import BULK, BATCH
from itertools import combinations, product
import numpy as np
from scipy.stats import t

GROUPS = [np.flatnonzero(BATCH==c) for c in [0,1]]
PAIRINGS = np.array([list(a+b) for a,b in product(*(list(combinations(ii,3)) for ii in GROUPS))])
# A two-sided reference distribution under exchangeability within collections.
PERM = np.full((400,12),-1/6)
PERM[np.arange(400)[:,None],PAIRINGS] = 1/6
OBS = np.where(BULK,1/6,-1/6)
assert (np.all(PERM==OBS,axis=1)).sum()==1
assert np.array_equal(PERM.sum(0).round(10),np.zeros(12))
DF = 9
CRIT = t.ppf(.975,DF)


def centered(a):
    y = np.asarray(a,float).copy()
    for ii in GROUPS:
        y[...,ii] -= y[...,ii].mean(-1,keepdims=True)
    return y


def stat(y, exact=True):
    """Last axis indexes biological libraries. Multiple panels remain correlated."""
    y = np.asarray(y,float)
    assert y.shape[-1]==12 and np.isfinite(y).all()
    d = y@OBS
    e = centered(y) - d[...,None]*(BULK.astype(float)-.5)
    se = np.sqrt((e*e).sum(-1)/(DF*3))
    res = dict(effect=d,se=se,lo=d-CRIT*se,hi=d+CRIT*se,
               ctrl_mean=y[...,~BULK].mean(-1),mut_mean=y[...,BULK].mean(-1))
    for c,label in enumerate(['march','july']):
        yes = BATCH==c
        res[label] = y[...,yes&BULK].mean(-1)-y[...,yes&~BULK].mean(-1)
    if exact:
        res['permutations'] = (np.abs(y@PERM.T)>=np.abs(d[...,None])-1e-10).sum(-1)
        res['sep_up'] = y[...,BULK].min(-1)>y[...,~BULK].max(-1)
        res['sep_down'] = y[...,BULK].max(-1)<y[...,~BULK].min(-1)
    return res


def chromosome_jackknife(full, leave_one_out):
    """Intervals for genomic composition, conditional on all sampled libraries."""
    vals = np.asarray(leave_one_out,float)
    assert vals.shape[-1]==19 and np.isfinite(vals).all()
    se = np.sqrt((18/19)*((vals-vals.mean(-1,keepdims=True))**2).sum(-1))
    return dict(chr_se=se,chr_lo=full-t.ppf(.975,18)*se,chr_hi=full+t.ppf(.975,18)*se,
                omit_min=vals.min(-1),omit_max=vals.max(-1))
