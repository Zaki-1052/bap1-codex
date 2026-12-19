# investigations/nanopore/model_test.py
"""Compare projections to explicit least-squares designs with a toy zero stratum and real data."""
import argparse
from data import np,pd,TAB,write,profiles
from design import Design,measurements,predictor,safe_ratio,read_chrom,sites,support
from moments import terms,CHANNELS,H,T,A,C,S


def check(xs,g,counts,kind,share=False,equal_sites=False):
    x=xs[:,:7]
    assert np.all(np.linalg.matrix_rank(x)==7)
    z=measurements(counts)
    design=Design(kind,x,g,equal_sites)
    vals=terms(design,z,share)
    y=z.mean(axis=1) if kind=='dyad' else z[:,0]-z[:,1]
    # An explicit intercept per occupied tile in the dyad analysis. The strand analysis uses
    # one intercept per dyad before differencing and therefore no intercept on the differences.
    fixed=pd.get_dummies(g,dtype=float).to_numpy()
    if kind=='dyad':
        matrix=np.column_stack([x,fixed])
        t=y[:,T]
        q=safe_ratio(y[:,H],t)
        p=np.zeros(len(y))
        for group in np.unique(g):
            b=g==group
            if t[b].sum()>0:p[b]=y[b,H].sum()/t[b].sum()*t[b]
    else:
        matrix=x
        t0,t1=z[:,0,T],z[:,1,T]
        t=safe_ratio(2*t0*t1,t0+t1)
        q=safe_ratio(z[:,0,H],t0)-safe_ratio(z[:,1,H],t1)
        p=y[:,T]*safe_ratio(z[:,:,H].sum(1),z[:,:,T].sum(1))
    yfull=np.column_stack([y,p,y[:,H]-p,q if share else np.zeros(len(y))])
    w=np.sqrt(design.weight)
    beta=np.linalg.lstsq(matrix*w[:,None],yfull*w[:,None],rcond=None)[0][:7]
    est=np.linalg.solve(vals['cov'],vals['cross'])
    np.testing.assert_allclose(est,beta,rtol=1.e-9,atol=1.e-10)
    w*=np.sqrt(t)
    beta_t=np.linalg.lstsq(matrix*w[:,None],q*w,rcond=None)[0][:7]
    est_t=np.linalg.solve(vals['tcov'],vals['cross'][:,C])
    np.testing.assert_allclose(beta_t,est_t,rtol=1.e-9,atol=1.e-10)
    np.testing.assert_allclose(vals['ysum']/vals['total'][0],np.average(yfull,axis=0,weights=design.weight),atol=1e-10)
    np.testing.assert_allclose(vals['total'][2]/vals['total'][1],np.average(q,weights=design.weight*t),atol=1e-10)
    return dict(kind=kind,n=len(x),tiles=design.units,equal_sites=equal_sites,positive=share,
                zeros=(t==0).sum(),max_gap=np.max(np.abs(est-beta)),max_gap_weighted=np.max(np.abs(est_t-beta_t)))


def run(real):
    rng=np.random.default_rng(370091)
    profile=profiles()
    results=[]
    if not real:
        sizes=rng.integers(2,15,23)
        g=np.repeat(np.arange(len(sizes)),sizes)
        code=rng.integers(0,4096,len(g))
        base=rng.integers(1,21,size=(len(g),2,7))
    else:
        d=read_chrom('chr14')
    for positive in [False,True]:
        if not real:
            counts=base.copy()
            if not positive:
                counts[g==0,:,:2]=0
                counts[::5,1,:2]=0
        else:
            good=sites(d,support(d,'positive' if positive else 'primary',profile))
            # Include both assembly orientations, with complete tiles for the regression.
            group=d['region']
            ids=[np.unique(group[good&mask])[:22] for mask in [d['inverted'],~d['inverted']]]
            assert min(map(len,ids))>10
            take=good&np.isin(group,np.concatenate(ids))
            g=group[take]
            counts=d['mouse'][take,0]
            code=d['words'][take]
        for kind in ['dyad','strand']:
            xs=predictor(profile,code,kind)
            for site in [False,True]:
                results.append(check(xs,g,counts,kind,positive,site))
    table=pd.DataFrame(results)
    print(table.to_string(index=False))
    write(table,TAB/('verify_observed.tsv' if real else 'verify_simulated.tsv'))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--observed',action='store_true')
    run(ap.parse_args().observed)
