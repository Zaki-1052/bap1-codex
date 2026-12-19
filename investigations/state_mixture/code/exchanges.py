# investigations/state_mixture/code/exchanges.py
"""Closed-form limits for shifting a fixed amount of anchor signal out of mature granule."""
from model import *
from panels import STATE_PAIRS
from effects import stat


def root(target, d_a,d_b):
    # Fold = (1+q*d_a)/(1+q*d_b), with q absolute denominator weight exchanged.
    t = 2.**target
    den = d_a-t*d_b
    if np.isclose(den,0):
        return np.nan
    return (t-1.)/den


def solve(base,src,donor,ref,delta,lo,hi):
    p = ref@base
    d1,d2 = (ref[:,donor]-ref[:,src])/p
    limit = base[src]
    full = np.log2((1+limit*d1)/(1+limit*d2))
    estimate = root(delta,d1,d2)
    lower,upper = (lo,hi) if full>=0 else (hi,lo)
    ok = max(lo,min(0,full))<=min(hi,max(0,full))
    low = high = np.nan
    if ok:
        low = 0. if lo<=0<=hi else root(lower,d1,d2)
        high = limit if lo<=full<=hi else root(upper,d1,d2)
        assert 0.<=low+1.e-8 and high<=limit+1.e-8 and low<=high+1.e-8
    matched = np.isfinite(estimate) and 0.<=estimate<=limit
    if matched:
        q = base.copy()
        q[src]-=estimate
        q[donor]+=estimate
        y = expected(ref,base,q)
        np.testing.assert_allclose(y[0]-y[1],delta,atol=1e-9)
    return dict(max_exchange=limit,full_exchange=full,q_point=estimate if matched else np.nan,
                q_min=low,q_max=high,within_interval=ok)


def start(name):
    base = np.zeros(len(STATES))
    if name=='pure':
        base[0]=1.
    elif name=='mixed':
        # This illustrative composition borrows the relative P63 composition of the 10
        # included alternatives. It is deliberately not fitted to any lab marker data.
        ud = class_index().groupby('state').anchor_signal.sum()
        z = ud.loc[OTHER].to_numpy()
        base[0]=.9
        base[-len(OTHER):]=.1*z/z.sum()
    else:
        raise ValueError(name)
    return base


def run():
    shifts, ranges = [], []
    pair_names = [('pair/'+a+'_vs_'+b,'pair/'+b+'_vs_'+a) for a,b in STATE_PAIRS]
    for mode in ['main','buffer','wide','partial','distant']:
        for arm,sex in HELDOUT.items():
            for split in ['11','22']:
                spec = Spec(mode=mode,train=arm,reference=sex,split=split)
                d,v = records(spec)
                for a,b in PAIR_TARGETS+(pair_names if split=='11' else []):
                    ids = d.index.get_indexer([a,b])
                    assert min(ids)>=0
                    ref = d.loc[[a,b],STATES].to_numpy()
                    assert (ref>0).all()
                    logratio = stat(np.log2(v[ids[0]]/v[ids[1]]))
                    u = np.log2(ref[0]/ref[1])
                    meta = dict(mode=mode,train=arm,ref=sex,split=split,a=a,b=b,**logratio)
                    ranges.append(dict(**meta,pure_range=u.max()-u.min(),low=STATES[u.argmin()],
                                 high=STATES[u.argmax()],**dict(zip(STATES,u))))
                    for background in ['pure','mixed']:
                        base = start(background)
                        for j,c in enumerate(STATES[1:],1):
                            s = solve(base,0,j,ref,logratio['effect'],logratio['lo'],logratio['hi'])
                            shifts.append(dict(**meta,origin=background,donor=c,
                                 **s,receiver_at_ten=np.log2((1+.1*(ref[0,j]-ref[0,0])/(ref@base)[0])/
                                                         (1+.1*(ref[1,j]-ref[1,0])/(ref@base)[1]))))
    tab = pd.DataFrame(shifts)
    write(tab,'single_exchange.tsv.gz')
    write(pd.DataFrame(ranges),'reference_ratios.tsv.gz')
    print(tab.query("mode=='main' and origin=='pure' and split=='11' and train=='F' and "
                    "donor in ['P14diff','P14mat','P07pro','Oligo']")[[
          'a','b','donor','effect','lo','hi','receiver_at_ten','full_exchange','q_point','q_min','q_max'
            ]].round(3).to_string(index=False))


if __name__=='__main__':
    run()
