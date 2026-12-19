# investigations/nanopore/design.py
"""Common eligibility, measurement and regional definitions. All rates here are fractions."""
from data import (np,TAB,get_map,grid,counts,profiles,COUNT_FIELDS,LIBRARIES,MOUSE_NAMES)
import regions
from dataclasses import dataclass


MICE=MOUSE_NAMES
LAB=['P12_control','P12_mutant','adult_control','adult_mutant']
TECH=['tech_'+t for t in LIBRARIES]
MAIN=['all','stable','gain','loss','gain_both','gain_neither','gain_ac','gain_ac_loss','loss_ac','loss_ac_loss']
KEY=['all','stable','gain','loss','gain_both','gain_ac_loss','loss_ac_loss']
CHANNELS=['T','M','H','untyped','valid','failed','no_call','different','deleted','min_H','max_H']
assert COUNT_FIELDS==['H','M','C','del','fail','diff','nocall']


def safe_ratio(n,d):
    """Zero in empty denominators only for terms with zero weight or for later explicit exclusion."""
    return np.divide(n,d,out=np.zeros(np.broadcast_shapes(np.shape(n),np.shape(d))),where=d>0)


def read_chrom(chrom):
    d=regions.get(chrom)
    idx=d['index']
    pos10,pos39,steps,visible,full=get_map(chrom)
    raw=counts(chrom)[idx]
    pos,code,shift,other=grid(chrom)
    np.testing.assert_array_equal(pos,pos10)
    np.testing.assert_array_equal(pos[idx]//500,d['start'][d['region']]//500)
    np.testing.assert_array_equal(code[idx],d['words'])
    np.testing.assert_array_equal(shift[idx],d['shift'])
    np.testing.assert_array_equal(other[idx],d['other'])
    assert np.all((steps!=0)==(pos39>=0))
    assert np.all(np.isin(steps,[-1,0,1])) and np.all(~visible|(steps!=0))
    assert np.min(code[idx])>=0 and np.min(shift[idx])>=0
    assert not np.any(raw[~visible[idx]])
    m=raw.reshape(len(idx),2,2,2,len(COUNT_FIELDS)).sum(axis=2,dtype='i4')
    valid=raw[:,:,:,:3].sum(axis=3,dtype='i4')
    assert (valid.min(axis=(1,2))>=0).all()
    d.update(raw=raw,mouse=m,visible=visible[idx],full=full[idx],exact=steps[idx]!=0,
             inverted=steps[idx]<0,valid=valid,minimum=valid.min(axis=(1,2)),
             modified=m[:,:,:,:2].sum(axis=3,dtype='i4').min(axis=(1,2)),pos=pos[idx])
    return d


def support(d,version,profile):
    """Always apply the selection before dropping tiles with too few remaining sites."""
    g=d['region']
    good=d['minimum']>=5
    if version=='lab_full':return np.ones(len(g),bool)
    if version=='visible':return d['visible']
    if version=='min1':return d['minimum']>0
    if version=='min10':return d['minimum']>=10
    if version=='positive':return good&(d['modified']>0)
    if version=='mod5':return good&(d['modified']>=5)
    if version=='no_extra':return good&(profile[2][0,d['words'],-1]<0)
    if version=='full_context':return good&d['full']
    if version=='full_tile':
        bad=np.bincount(g,weights=~good,minlength=len(d['start']))
        return bad[g]==0.
    if version=='lower_gc':return good&(d['gc'][g]<=350)
    if version=='limit_free':return good&~profile[3][d['words']]
    if version=='uninverted':return good&~d['inverted']
    if version=='palindrome':return good&(d['words']==profile[1][d['words']])
    if version in ['primary','shifted','site_weights','within_support','technical','geometric']:return good
    raise ValueError(version)


def sites(d,eligible,minimum=2):
    g=d['region']
    n=np.bincount(g[eligible],minlength=len(d['start']))
    return eligible&(n[g]>=minimum)


def measurements(count):
    """Return plus and minus fractions from one library or the two technical runs of one mouse."""
    h,m,c,deleted,fail,diff,nocall=count.astype('i4',copy=False).transpose(2,0,1)
    valid=h+m+c
    attempted=valid+fail+deleted+diff+nocall
    # Lower and upper H include all low-confidence calls with the indicated extreme assignments.
    base=valid+fail
    return np.stack([safe_ratio(h+m,valid),safe_ratio(m,valid),safe_ratio(h,valid),np.zeros_like(m),valid,
                     safe_ratio(fail,base),safe_ratio(nocall,attempted),safe_ratio(diff,attempted),
                     safe_ratio(deleted,attempted),safe_ratio(h,base),safe_ratio(h+fail,base)],axis=-1)


def lab_levels(raw,selected):
    """An arithmetic mean across held-out pools. There is no reverse-strand split in evoC exports."""
    m,h,t,c=raw[:,selected].astype('i4').transpose(2,0,1)
    v=t+c
    assert np.all(v>0) and np.all(m+h<=t)
    # Unknown quantities are explicitly excluded when reporting this assay.
    y=np.zeros((len(raw),len(CHANNELS)),dtype='f8')
    y[:,:5]=np.column_stack([(t/v).mean(1),(m/v).mean(1),(h/v).mean(1),((t-m-h)/v).mean(1),v.mean(1)])
    return y


def response_sources(d,idx,key,samples):
    lab=regions.held(key)
    for name in samples:
        if name in MICE:
            yield name,measurements(d['mouse'][idx,MICE.index(name)])
        elif name in TECH:
            yield name,measurements(d['raw'][idx,TECH.index(name)])
        elif name in LAB:
            yield name,lab_levels(d['lab'][idx],lab[LAB.index(name)])
        else:raise KeyError(name)


def predictor(profile,code,kind,version='primary'):
    _,rev,scores,_=profile
    if kind=='dyad':
        return scores[2 if version=='geometric' else 0,code]
    if kind=='strand':
        # Last two columns (GC and additional CpGs) cancel identically.
        x=scores[-2,code]-scores[-2,rev[code]]
        assert np.max(np.abs(x[:,7:]))<1.e-10
        return x
    raise ValueError(kind)


@dataclass
class Design:
    """Equal weight per lab-defined tile. Compare distinct dyads within it, or the two strands per dyad."""
    kind:str
    x:np.ndarray
    groups:np.ndarray
    site_weights:bool=False

    def __post_init__(self):
        assert self.kind in ['dyad','strand']
        assert len(self.x)==len(self.groups) and len(self.x)>0 and np.min(np.diff(self.groups))>=0
        self.start=np.r_[0,np.flatnonzero(np.diff(self.groups))+1]
        self.n=np.diff(np.r_[self.start,len(self.x)])
        self.units=len(self.start)
        assert self.n.min()>=2
        self.weight=np.ones(len(self.x)) if self.site_weights else np.repeat(1./self.n,self.n)
        if self.kind=='dyad':
            means=self.reduce(self.x)/self.n[:,None]
            centered=self.x-np.repeat(means,self.n,axis=0)
        else:centered=self.x
        self.weighted_x=centered*self.weight[:,None]
        self.cov=self.weighted_x.T@self.x
        np.testing.assert_allclose(self.cov,self.cov.T,atol=1e-7)
        self.xsum=self.weighted_x.sum(0)
        if self.kind=='dyad':assert np.max(np.abs(self.xsum))<1e-7

    def reduce(self,values):
        return np.add.reduceat(values,self.start,axis=0)
