# investigations/state_mixture/code/projection.py
"""Estimate how much of the signal recurring in both collections projects onto normal profiles."""
from argparse import ArgumentParser
from itertools import product
from time import monotonic
from common import *
from model import class_names
from panels import read_panels,eligible
from effects import PERM,chromosome_jackknife

BASES = {
    'adult_gc':[GC],
    'mature':[GC,*OTHER],
    'P14_and_P63':[GC,'P14diff','P14mat'],
    'granule':[GC,*EARLIER],
    'states':STATES,
    'fine':class_names('fine')
}
TARGETS = ['G_all','G_both','G_neither','L_all','L_acloss','L_rest']


def projection(cov,k):
    """Unrestricted linear span. The last k columns are outcomes."""
    xx = cov[:-k,:-k]
    xy = cov[:-k,-k:]
    yy = cov[-k:,-k:]
    vals,vec = np.linalg.eigh(xx)
    keep = vals>vals.max()*1.e-10
    u = (vec[:,keep].T@xy)/np.sqrt(vals[keep,None])
    proj = u.T@u
    assert np.linalg.eigvalsh(yy-proj).min()>-1.e-7*max(1.,np.trace(yy))
    return yy,proj,int(keep.sum())


def contrast(remove=()):
    """Equal weight per library in each genotype within each collection."""
    res = []
    for j in [0,1]:
        ok = (BATCH==j)&~np.isin(np.arange(12),list(remove))
        c = (ok&~BULK).astype(float)
        m = (ok&BULK).astype(float)
        assert c.sum()>0 and m.sum()>0
        res.append(m/m.sum()-c/c.sum())
    return np.array(res)


def decompose(full,projected,col):
    a,b = col
    t = a@full@b
    p = a@projected@b
    qa = a@projected@a
    qb = b@projected@b
    # A fraction of shared variation requires positive cross-sample signal.
    ratio = p/t if t>1.e-12 else np.nan
    q1 = (2*p-qa)/t if t>1.e-12 else np.nan
    q2 = (2*p-qb)/t if t>1.e-12 else np.nan
    return dict(total=t,in_span=p,residual=t-p,fraction=ratio,
                predicted_MJ=q1,predicted_JM=q2,
                march=a@full@a,july=b@full@b,projected_march=qa,projected_july=qb)


def stats(full,proj,remove=()):
    d = decompose(full,proj,contrast(remove))
    c = []
    for j in [0,1]:
        ok = ~BULK&(BATCH==j)&~np.isin(np.arange(12),list(remove))
        c.append(ok.astype(float)/sum(ok))
    base = decompose(full,proj,c)
    d.update(control_total=base['total'],control_span=base['in_span'],control_fraction=base['fraction'])
    return d


def checks(full,p):
    summary = stats(full,p)
    influence = pd.DataFrame([stats(full,p,[j]) for j in range(12)])
    d = dict(leave_library_min=influence.fraction.min(),leave_library_max=influence.fraction.max(),
             leave_library_residual_min=influence.residual.min(),leave_library_total_min=influence.total.min())
    for part,matrix in [('total',full),('in_span',p),('residual',full-p)]:
        # Test exchangeability of the fixed residualized library vectors, within collection.
        perm = PERM[:,BATCH==0]@(4*matrix[np.ix_(BATCH==0,BATCH==1)])
        scores = (perm*PERM[:,BATCH==1]).sum(1)
        assert np.any(np.abs(scores-summary[part])<1.e-10)
        d['perm_'+part] = (np.abs(scores)>=abs(summary[part])-1.e-12).sum()
    return {**summary,**d}


def group_sets(x,p,mode):
    clear,anchor = eligible(x,mode)
    result = dict(whole=np.flatnonzero(clear),away=np.flatnonzero(anchor),
             proximal_to_targets=np.flatnonzero(clear&~anchor),distal=np.flatnonzero(clear&x.primary))
    w = p[(p['mode']==mode)&p.name.isin(TARGETS)&p.split.eq('11')]
    result.update(w.set_index('name').ordered_ids.to_dict())
    return result


def normal(n,base):
    a = n.to_numpy(dtype=float)
    return pd.DataFrame(a/a[base].mean(0),columns=n.columns)


def autosome_moments(x,y,i):
    """Sufficient statistics by chromosome, retaining all library covariances."""
    v = y[i]
    g = x.chrom.to_numpy()[i]
    records = []
    for c in AUTO:
        u = v[g==c]
        records.append((len(u),u.sum(0),u.T@u))
    return tuple(np.stack(a,axis=0) for a in zip(*records))


def center(s):
    n,v,q = s
    return q/n-np.outer(v/n,v/n)


def measure(x,indices,features,signal,base,meta,check,with_chr):
    y = np.column_stack([features,signal])
    k = signal.shape[1]
    assert len(indices)>10*features.shape[1]
    if with_chr:
        parts = autosome_moments(x,y,indices)
        main = tuple(u.sum(0) for u in parts)
        cov = center(main)
    else:
        main = y[indices]
        cov = np.cov(main,rowvar=False,bias=True)
    full,p,rank = projection(cov,k)
    value = checks(full,p)
    if check:
        # Independent least squares on the design matrix also tests the covariance identities.
        sub = y[indices]
        sub -= sub.mean(0)
        a,b = sub[:,:-k],sub[:,-k:]
        est = np.linalg.lstsq(a,b,rcond=1.e-5)[0]
        z = a@est
        np.testing.assert_allclose(b.T@b/len(a),full,atol=2.e-8)
        np.testing.assert_allclose(z.T@z/len(a),p,atol=2.e-8)
        direct = ((b-z)@contrast().T)
        np.testing.assert_allclose((direct[:,0]*direct[:,1]).mean(),value['residual'],atol=2.e-8)
        print('Independent residual check',meta['group'],base,flush=True)
    summary = dict(**meta,basis=base,rank=rank,n=len(indices),**value)
    omit = []
    if with_chr:
        for j,c in enumerate(AUTO):
            sub = tuple(s-k[j] for s,k in zip(main,parts))
            t,q,_ = projection(center(sub),signal.shape[1])
            z = stats(t,q)
            omit.append(dict(**meta,basis=base,omit=c,**z))
        if np.isfinite(value['fraction']) and all(np.isfinite(r['fraction']) for r in omit):
            summary.update(chromosome_jackknife(value['fraction'],[r['fraction'] for r in omit]))
        summary['resid_min_omit'] = min(r['residual'] for r in omit)
    return summary,omit


def stratified(x,indices,features,signal,meta):
    """Allow an independent normal model in 5 × 4 × 2 strata insensitive to mutant ATAC."""
    r = features[indices]
    y = signal[indices]
    g = x.iloc[indices]
    quintiles = pd.qcut(r[:,0],5,labels=False,duplicates='drop')
    gc = pd.qcut(g.gc,4,labels=False,duplicates='drop').to_numpy()
    groups = np.asarray(quintiles)+5*gc+20*g.tss_distance.le(2000).astype(int).to_numpy()
    assert np.isfinite(groups).all()
    total = np.zeros((12,12))
    projected = total.copy()
    rank = 0
    for key in np.unique(groups):
        use = groups==key
        f = np.column_stack([np.ones(use.sum()),r[use],y[use]])
        m,v,k = projection(f.T@f,12)
        total+=m
        projected+=v
        rank+=k
    base = np.outer(y.mean(0),y.mean(0))
    yy = total/len(y)-base
    pp = projected/len(y)-base
    np.testing.assert_allclose(yy,np.cov(y,rowvar=False,bias=True),atol=1.e-9)
    return dict(**meta,basis='strata',rank=rank-1,n=len(indices),**checks(yy,pp))


def fit(data,normal_counts_all):
    x,p,y = data
    obs,omit = [],[]
    for mode,assay,scale in [('main',assay,'anchor') for assay in ASSAYS]+[
             ('main','end','panel'),('partial','end','anchor'),('buffer','end','anchor')]:
        print(mode,assay,scale,flush=True)
        clear,anchor = eligible(x,mode)
        r = normal(normal_counts_all,anchor)
        sets = group_sets(x,p,mode)
        c = y[assay]
        for name,ii in sets.items():
            scope = mode=='main' and assay=='end' and scale=='anchor'
            classes = list(BASES) if scope else ['states']
            den = c[anchor].mean(0) if scale=='anchor' else c[ii].mean(0)
            q = c/den
            meta = dict(mode=mode,assay=assay,scale=scale,group=name)
            for key in classes:
                rr = r[BASES[key]].to_numpy()
                check = scope and name in ['whole','away','G_both','L_acloss'] and key=='states'
                value,drops = measure(x,ii,rr,q,key,meta,check,scope)
                obs.append(value)
                omit.extend(drops)
            if scope and name in ['whole','away','proximal_to_targets','distal']:
                obs.append(stratified(x,ii,r[STATES].to_numpy(),q,meta))
    ans = pd.DataFrame(obs)
    write(ans,'projection.tsv')
    write(pd.DataFrame(omit),'projection_chromosomes.tsv.gz')
    print(ans.query("mode=='main' and assay=='end' and scale=='anchor' and "
                    "(basis in ['states','strata'] or group=='whole')")[[
                'group','basis','rank','n','control_fraction','total','in_span','fraction',
                'predicted_MJ','predicted_JM','leave_library_min','leave_library_max',
                'perm_residual','resid_min_omit']].round(4).to_string(index=False))


def transfer(x,p,external):
    """Measure attenuation of a simple state shift when the second reference is used for fitting."""
    _,anchor = eligible(x,'main')
    r = {s:normal(q,anchor) for s,q in external.items()}
    out = []
    for train,test in [('F','M'),('M','F')]:
        full = r[test][STATES].to_numpy()
        base = full[:,[0]]
        shift = full[:,1:]-base
        # A non-granule mixture weighted by captured P63 distant sites in the test sample.
        counts = external[test][OTHER].to_numpy()[anchor].sum(0)
        other = r[test][OTHER].to_numpy()@(counts/counts.sum())
        y = np.c_[shift,other-base[:,0]]
        donors = [*STATES[1:],'pooled_others']
        for label,ii in group_sets(x,p,'main').items():
            z = y[ii]
            for key in ['granule','states','fine']:
                training = r[train][BASES[key]].to_numpy()[ii]
                cov = np.cov(np.c_[training,z],rowvar=False,bias=True)
                total,proj,_ = projection(cov,len(donors))
                for j,donor in enumerate(donors):
                    out.append(dict(train=train,test=test,group=label,basis=key,n=len(ii),contrast=donor,
                                    total=total[j,j],in_span=proj[j,j],fraction=proj[j,j]/total[j,j]))
    tab = pd.DataFrame(out)
    write(tab,'projection_transfer.tsv')
    print(tab.query("group=='whole' and basis=='states'")[[
          'train','test','contrast','fraction']].round(3).to_string(index=False))


def calibrated(data,normal_all):
    """Estimate site recovery using one control per batch, excluding both from the projection."""
    x,p,y = data
    _,anchor = eligible(x,'main')
    c = y['end']/y['end'][anchor].mean(0)
    r = normal(normal_all,anchor)[STATES].to_numpy()
    ext = normal_all[OTHER].to_numpy()[anchor].sum(0)
    adult = r[:,0]*.9+.1*r[:,-len(OTHER):]@(ext/ext.sum())
    records = []
    for omit in product(*[np.flatnonzero(~BULK&(BATCH==j)) for j in (0,1)]):
        actual = c[:,omit].mean(1)
        for tau in [0.25,1.,np.inf]:
            # Infinite prior is the same uncalibrated projection with exactly the same controls omitted.
            h = np.ones(len(x)) if np.isinf(tau) else (actual+tau)/(adult+tau)
            adjusted = np.c_[h[:,None]*r,c]
            for key,ii in group_sets(x,p,'main').items():
                cov = np.cov(adjusted[ii],rowvar=False,bias=True)
                total,proj,_ = projection(cov,12)
                d = stats(total,proj,omit)
                records.append(dict(group=key,prior=tau,n=len(ii),old=NAMES[omit[0]],new=NAMES[omit[1]],**d))
    tab = pd.DataFrame(records)
    write(tab,'projection_calibrated.tsv')
    print(tab.groupby(['group','prior']).agg(n=('n','first'),fraction=('fraction','mean'),
                   smallest=('fraction','min'),largest=('fraction','max'),
                   ctrl=('control_fraction','mean')).round(3).to_string())


def main():
    x = positions()
    p = read_panels()
    y = {assay:bulk_counts(assay) for assay in ASSAYS}
    r = normal_counts(x,'both',True)
    fit((x,p,y),r)
    transfer(x,p,{s:normal_counts(x,s,True) for s in ['F','M']})
    calibrated((x,p,y),r)


if __name__=='__main__':
    main()
