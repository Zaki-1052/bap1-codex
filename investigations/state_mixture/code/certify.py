# investigations/state_mixture/code/certify.py
"""Verify ratio certificates from source observations, without invoking the mixture solver."""
from common import *
from scipy.stats import t

IDS = ['train','reference','mode','split','assay','classes','origin','rule','scope']


def raw_sources():
    x = parquet(OUT/'elements.parquet')
    order = x.order.to_numpy()
    marker = x.clear.to_numpy()&x.away.to_numpy()
    y = parquet(OUT/'elements_end.parquet')[NAMES].to_numpy(dtype=float)
    bulk = y/y[marker].mean(0)
    m = readtab(OUT/'states.tsv')
    f = readtab(OUT/'pseudotime.tsv')
    cells = readtab(RAW/'samples.tsv')
    full = np.memmap(RAW/'counts.i4',dtype='<i4',mode='r',shape=(len(cells),NREF))
    sub = np.memmap(K/'fine.i4',dtype='<i4',mode='r',shape=(len(f),NREF))
    profiles = {}
    for sex in ['F','M']:
        panel = {}
        for rec in m[m.Sex==sex].itertuples():
            k = cells.index[cells.key_id==rec.key_id].item()
            v = full[k,order].astype(float)
            panel[rec.state] = v/v[marker].mean()
        for rec in f[f.Sex==sex].itertuples():
            v = sub[rec.Index,order].astype(float)
            panel[rec.level+'Q'+str(rec.quarter)] = v/v[marker].mean()
        panel['uniform'] = np.ones(len(marker))
        profiles[sex] = pd.DataFrame(panel)
    return marker,bulk,profiles


def reconstruct(marker,bulk,profiles):
    p = parquet(OUT/'panels.parquet')
    m = readtab(OUT/'match_reference.tsv.gz')
    w = parquet(OUT/'match_reference_weights.parquet')
    profiles_by_label = {}
    all_observations = {}
    for arm,ref in [('M','F'),('F','M')]:
        x = profiles[ref].to_numpy()
        data = {}
        reference = {}
        for rec in p[p['mode'].eq('main')].itertuples():
            if rec.kind=='target' and rec.split=='11':
                key = rec.name
                assert not marker[rec.ordered_ids].any()
            elif rec.arm==arm and rec.kind in ['specific','pair','bright','similar']:
                key = rec.kind+'/'+rec.name
                assert marker[rec.ordered_ids].all()
            else:
                continue
            ids = rec.ordered_ids
            assert len(np.unique(ids))==rec.number
            data[key] = np.sum(bulk[ids],axis=0)/len(ids)
            reference[key] = np.sum(x[ids],axis=0)/len(ids)
        keep = (m.train==arm)&(m.assay=='end')&(m.context=='reference')&(m.classes=='states')
        for rec in m[keep].itertuples():
            if rec.comparison=='anchor' or rec.group not in ['R_gain','G_both','L_acloss']:
                continue
            assert rec.test==ref
            for side,label in [('a',rec.group),('b',rec.comparison)]:
                weights = w[(w.fit_id==rec.fit_id)&(w.side==side)]
                ids = weights.id.to_numpy()
                assert np.isclose(weights.weight.sum(),1.)
                assert not marker[ids].any()
                key = 'matched/'+label
                data[key] = np.sum(bulk[ids]*weights.weight.to_numpy()[:,None],axis=0)
                reference[key] = np.sum(x[ids]*weights.weight.to_numpy()[:,None],axis=0)
        profiles_by_label[arm] = pd.DataFrame.from_dict(reference,orient='index',columns=profiles[ref].columns)
        all_observations[arm] = data
    return all_observations,profiles_by_label


def independent_contrast(first,second):
    # Reconstruct the mean-ratio derivative, then use a direct least-squares model.
    main = []
    delta = []
    for y in [first,second]:
        v = np.empty(12)
        for g in [False,True]:
            keep = BULK==g
            mu = np.mean(y[keep])
            v[keep] = np.log2(mu)+(y[keep]-mu)/(np.log(2)*mu)
        main.append(v)
        delta.append(np.log2(np.mean(y[BULK])/np.mean(y[~BULK])))
    y = main[0]-main[1]
    design = np.column_stack([np.ones(len(y)),BATCH,BULK])
    beta,ss,rank,_ = np.linalg.lstsq(design,y,rcond=None)
    assert rank==3
    se = np.sqrt((ss.item()/9)*np.linalg.inv(design.T@design)[2,2])
    np.testing.assert_allclose(beta[2],delta[0]-delta[1],atol=1.e-12)
    return beta[2],se


def prior(label,states):
    # Reconstruct as a square matrix with mutant classes on rows and controls on columns.
    term,name = label.split('_given_')
    j = states.index(name)
    p = np.zeros((len(states),len(states)))
    plain = [v.split('Q')[0] for v in states]
    gc = np.isin(plain,[GC,*EARLIER]).astype(float)
    if term=='ctrl_mature':
        p[j,:] = .7-np.equal(plain,GC).astype(float)
    elif term=='ctrl_early':
        p[j,:] = np.isin(plain,EARLIER).astype(float)-.02
    elif term=='mut_granule':
        p[:,j] = .5-gc
    elif term=='ctrl_granule':
        p[j,:] = .5-gc
    else:
        raise ValueError(label)
    return p


def main():
    y,ref = reconstruct(*raw_sources())
    summary = readtab(OUT/'paired_primary.tsv')
    tests = readtab(OUT/'paired_primary_observations.tsv.gz')
    duals = readtab(OUT/'paired_primary_proof.tsv.gz')
    outer = readtab(OUT/'paired_primary_outer.tsv.gz')
    terms = {}
    obs = {}
    for arm in ['F','M']:
        for name in tests[tests.train==arm].name.unique():
            a,b = name.split('__')
            obs[arm,name] = independent_contrast(y[arm][a],y[arm][b])
    checks = []
    positive = []
    for key,u in tests.groupby(IDS):
        tag = dict(zip(IDS,key))
        h = (summary[IDS]==list(key)).all(axis=1)
        table = summary[h].iloc[0]
        assert h.sum()==1 and len(u)==table.n_ratios
        core = tag['classes']=='states'
        states = list(STATES) if core else [v for v in ref[tag['train']] if v not in [GC,'P14diff','P14mat']]
        assert len(states)==table.n_states
        n = len(states)
        critical = t.ppf(1.-.025/(len(u) if tag['rule']=='simultaneous' else 1),9)
        v = outer[(outer[IDS]==list(key)).all(axis=1)]
        z = np.zeros((n,n))
        for row in v.itertuples():
            z[states.index(row.case),states.index(row.control)] = row.value
        assert abs(z.sum()-1.)<1.e-8 and z.min()>=0.
        assert np.linalg.matrix_rank(z,tol=1.e-7)==table['rank']
        formulas = {}
        diffs = []
        for row in u.itertuples():
            d,se = obs[tag['train'],row.name]
            allowed = se*critical
            np.testing.assert_allclose([d,se,allowed],[row.effect,row.se,row.allowed],atol=2.e-10)
            name1,name2 = row.name.split('__')
            a,b = ref[tag['train']].loc[[name1,name2],states].to_numpy()
            direct = np.log2((a@z@b)/(b@z@a))
            np.testing.assert_allclose(direct,row.outer_prediction,atol=2.e-8)
            diffs.append(abs(direct-d)-allowed)
            cross = np.multiply.outer(a,b)
            formulas['upper '+row.name] = (cross-2**(d+allowed)*cross.T)/cross.max()
            formulas['lower '+row.name] = (2**(d-allowed)*cross.T-cross)/cross.max()
        assert max(diffs)<=table.extra_hi+1.e-3
        cert = duals[(duals[IDS]==list(key)).all(axis=1)]
        missing = bool(table.compatible_outer)
        assert (len(cert)==0)==missing
        min_val = np.nan
        if not missing:
            assert cert.weight.min()>=0 and abs(cert.weight.sum()-1.)<1.e-8
            matrix = np.zeros((n,n))
            for term in cert.itertuples():
                value = formulas[term.term] if term.term in formulas else prior(term.term,states)
                matrix += term.weight*value
            min_val = matrix.min()
            np.testing.assert_allclose(min_val,table.certificate_margin,atol=1.e-9)
            assert min_val>1.e-9
            if tag['origin']=='free' and tag['scope']=='all' and tag['rule']=='simultaneous':
                for i,j in np.ndindex(n,n):
                    positive.append(dict(train=tag['train'],classes=tag['classes'],
                                  mutant=states[i],control=states[j],value=matrix[i,j]))
        checks.append(dict(**tag,n=len(u),terms=len(cert),combinations=n*n,minimum=min_val,
                           largest_outer_excess=max(diffs)))
    final = pd.DataFrame(checks)
    assert len(final)==len(summary)
    print('All direct ratios, saved optimizing matrices, and',final.minimum.notna().sum(),
          'positive certificates verified. Minimum certificate element',final.minimum.min())
    write(final,'proof_checks.tsv')
    write(pd.DataFrame(positive),'proof_values.tsv.gz')


if __name__=='__main__':
    main()
