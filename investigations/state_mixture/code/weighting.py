# investigations/state_mixture/code/weighting.py
"""Entropy balancing for a common measured reference profile."""
from common import *
from effects import stat,chromosome_jackknife
from scipy.special import logsumexp
from scipy.optimize import minimize
from scipy.stats import t
from itertools import combinations

RIDGE = 1.e-5
GRANULE = [GC,*EARLIER]
HOLDOUT = [('F','M'),('M','F'),('both','both')]


def transform(x):
    # Center and whiten, retaining all variation except numerical zero. Conditioning affects
    # where residual discrepancies fall when the populations have poor common support.
    x = x-x.mean(0)
    sd = x.std(0)
    x = x[:,sd>1.e-10]/sd[sd>1.e-10]
    v,p = np.linalg.eigh((x.T@x)/len(x))
    keep = v>max(v.max()*1.e-10,1.e-10)
    z = x@(p[:,keep]/np.sqrt(v[keep]))
    assert np.max(np.abs((z.T@z)/len(z)-np.eye(z.shape[1])))<1.e-4
    return z


def balance(xa,xb,method,ridge=RIDGE):
    """Regularized exponential tilting, with one or both samples allowed to reweight."""
    assert method in ['fixed','overlap']
    assert len(xa)>1 and len(xb)>1
    z = transform(np.vstack([xa,xb]))
    a,b = z[:len(xa)],z[len(xa):]
    def tilt(x,d):
        score = x@d
        norm = logsumexp(score)
        return norm-np.log(len(score)),np.exp(score-norm)
    if method=='fixed':
        wa = np.full(len(a),1./len(a))
        goal = a.mean(0)
    def objective(d):
        fb,wb = tilt(b,d)
        if method=='fixed':
            fa,ma = -goal@d,goal
        else:
            fa,weights = tilt(a,-d)
            ma = weights@a
        return fb+fa+.5*ridge*(d@d),wb@b-ma+ridge*d
    fit = minimize(objective,np.zeros(z.shape[1]),method='L-BFGS-B',jac=True,
                   options={'ftol':1.e-14,'gtol':1.e-8,'maxiter':2000,'maxls':50})
    if not fit.success or np.max(np.abs(fit.jac))>1.e-4:
        raise ArithmeticError((fit.message,np.max(np.abs(fit.jac)),method,len(a),len(b)))
    _,wb = tilt(b,fit.x)
    if method=='overlap':
        _,wa = tilt(a,-fit.x)
    assert np.isclose(wb.sum(),1.) and np.isclose(wa.sum(),1.)
    quality = dict(ess_a=1./(wa@wa),ess_b=1./(wb@wb),largest_a=wa.max(),largest_b=wb.max(),
                   norm=np.linalg.norm(fit.x),iterations=fit.nit,
                   max_standardized_gap=np.max(np.abs(wa@a-wb@b)))
    return wa,wb,quality


def derive(q,x,anchor,counts):
    """Keep normalization on the same distant universe regardless of the target."""
    profiles = {}
    for s in q:
        raw = q[s]
        f = raw/raw[anchor].mean(0)
        assert np.isfinite(f).all().all()
        profiles[s]=f
    scale = counts[anchor].mean(0)
    rel = counts/scale
    # Features from external sequence and annotations. Avoid deriving anything from mutant outcomes.
    tech = pd.DataFrame(dict(gc=x.gc/501.,gc_sq=(x.gc/501.)**2,cg=np.log1p(x.cg),
             gene=np.log1p(x.tss_distance),prox=x.tss_distance.le(2000).astype(float),
             cgi=x.cgi.astype(float),nearby=np.log1p(x.nearby_peak),ctcf=x.external_ctcf.astype(float),
             intergenic=x.annotation.eq('Intergenic').astype(float),margin=x.visible75/651.))
    y = {}
    for i,batch in enumerate(['March','July']):
        ids = (BATCH==i)&~BULK
        y[batch] = rel[:,ids].mean(1)
    return profiles,rel,tech,y


def features(profile,tech,ctrl,classes,context='reference'):
    out = profile[classes].copy()
    if context in ['context','baseline','scaled']:
        out = pd.concat([out,tech],axis=1)
        for col in [GC,'P14diff','P14mat']:
            out['log_'+col] = np.log1p(profile[col])
    if context in ['baseline','scaled']:
        assert ctrl is not None
        out['control'] = ctrl
        out['log_control'] = np.log2(ctrl+.25)
        if context=='scaled':
            # Plausible locus-specific recovery correction. This is a sensitivity only.
            estimated = .9*profile[GC]+.1*profile[OTHER].mean(1)
            correction = (ctrl+.25)/(estimated+.25)
            out[classes] = out[classes].multiply(correction,axis=0)
    assert out.columns.is_unique and np.isfinite(out.to_numpy(dtype=float)).all()
    return out


def profile_limits(mu_a,mu_b,all_states,adult_floor=0.):
    """Sharp maximum absolute log-ratio difference in two mixtures, given the measured profiles."""
    if (mu_b<=0).any() or (mu_a<=0).any():
        return np.nan
    a,b = np.asarray(mu_a),np.asarray(mu_b)
    if adult_floor>0.:
        g = all_states.index(GC)
        a = adult_floor*a[g]+(1-adult_floor)*a
        b = adult_floor*b[g]+(1-adult_floor)*b
    return np.ptp(np.log2(a/b))


def single_collection(y,test):
    # Independent evaluation in 3+3 laboratories from one collection.
    sel = BATCH==['March','July'].index(test)
    c = y[sel&~BULK]
    m = y[sel&BULK]
    d = m.mean()-c.mean()
    se = np.sqrt((c.var(ddof=1)+m.var(ddof=1))/3.)
    x = y[sel]
    reassigned = np.array([(2*x[list(sl)].sum()-x.sum())/3 for sl in combinations(range(6),3)])
    return dict(effect=d,se=se,lo=d-t.ppf(.975,4)*se,hi=d+t.ppf(.975,4)*se,
                ctrl_mean=c.mean(),mut_mean=m.mean(),permutations=(np.abs(reassigned)>=abs(d)-1.e-10).sum(),
                sep_up=m.min()>c.max(),sep_down=m.max()<c.min())


def compare(x,rel,ii,jj,wa,wb,test):
    ya = wa@rel[ii]
    yb = wb@rel[jj]
    if not (np.all(ya>0) and np.all(yb>0)):
        raise ValueError('Weighted count is zero in one or more libraries')
    ratio = np.log2(ya/yb)
    out = stat(ratio) if test=='all' else single_collection(ratio,test)
    # Inflate scrutiny when a few 25 kb blocks supply most of either estimate.
    def block_gap(idx,w):
        chrom = x.chrom.to_numpy()[idx]
        pos = x.center.to_numpy()[idx]//25000
        bins = pd.DataFrame(dict(chrom=chrom,bin=pos,w=w)).groupby(['chrom','bin']).w.sum().to_numpy()
        return len(bins),1./(bins@bins),np.max(bins),chrom
    na,ea,ma,ca = block_gap(ii,wa)
    nb,eb,mb,cb = block_gap(jj,wb)
    out.update(bins_a=na,bins_b=nb,ess25_a=ea,ess25_b=eb,top25_a=ma,top25_b=mb)
    leave = []
    for chrom in AUTO:
        a,b = ca!=chrom,cb!=chrom
        if not a.any() or not b.any() or wa[a].sum()<1.e-8 or wb[b].sum()<1.e-8:
            leave = []
            break
        qa = (wa[a]@rel[ii[a]])/wa[a].sum()
        qb = (wb[b]@rel[jj[b]])/wb[b].sum()
        if not ((qa>0).all() and (qb>0).all()):
            leave = []
            break
        r = np.log2(qa/qb)
        fit = stat(r) if test=='all' else single_collection(r,test)
        leave.append(fit['effect'])
    if leave:
        out.update(chromosome_jackknife(out['effect'],leave))
    return out,ya,yb
