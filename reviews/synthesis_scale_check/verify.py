# reviews/synthesis_scale_check/verify.py
"""Reconstruct 5 kb comparisons, sample uncertainty and compression ranges."""
import hashlib
from pathlib import Path
import platform
import sys

import numpy as np
import pandas as pd
import pyarrow as pa
import scipy
from scipy.stats import t, wasserstein_distance

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SOURCE = ROOT / 'investigations/gene_contacts/results'
LIBRARIES = ROOT / 'investigations/acquisition/results/libraries.tsv'
COORD = ['chrom', 'start', 'gene']
SCOPE = ['scope', 'reference', 'scale', 'statistic', 'bins', 'genes', 'mark']
FOCAL = ['ac20', 'P21ratio']
CONTROL = ['P21_input', 'P21_IP']
MARKS = ['H','M','T','S','F']
STAGES = ['P12', 'adult', 'interaction']


def save(table, name):
    table.to_csv(HERE / name, sep='\t', index=False, float_format='%.13g', na_rep='NA')


def data():
    meta = pd.read_table(LIBRARIES).sort_values('offset').reset_index(drop=True)
    assert meta.offset.to_list() == list(range(16)) and meta.sample_id.is_unique
    young = meta.loc[meta.stage == 'P12']
    older = meta.loc[meta.stage == 'adult']
    assert set(young.batch) == {3} and set(older.batch) == {1,2}
    assert young.groupby(['sex','condition']).size().tolist() == [2]*4
    assert older.groupby(['sex','batch','condition']).size().tolist() == [1]*8
    def group(d, by):
        return {k:part.offset.to_numpy() for k,part in d.groupby(by, sort=True)}
    pairs = {}
    for name, sub, factors in [('adult',older,['sex','batch']), ('P12',young,['sex'])]:
        entries = []
        for _, block in sub.groupby(factors):
            ids = group(block,'condition')
            entries.extend((u,v) for u in ids['control'] for v in ids['mutant'])
        pairs[name] = np.asarray(entries)
    assert pairs['adult'].shape == (4,2) and pairs['P12'].shape == (8,2)
    ids = group(meta,['stage','condition'])
    left = pd.read_parquet(SOURCE/'scale_input.parquet',
                           columns=COORD+['ac20','bin_count','log_tss'])
    secondary = pd.read_parquet(SOURCE/'secondary.parquet')
    grid = pd.read_parquet(SOURCE/'grid.parquet')
    for tab in [left,secondary,grid]:
        assert not tab.duplicated(['chrom','start']).any() and (tab.start % 5000 == 0).all()
    df = left.merge(secondary,on=COORD,validate='1:1').merge(grid,on=COORD,validate='1:1')
    assert len(df)==len(left)==len(secondary)==62567 and df.gene.nunique()==2922
    assert (df.groupby('gene').chrom.nunique()==1).all() and df.chrom.nunique()==19
    assert np.array_equal(df.bin_count, df.groupby('gene').start.transform('size'))
    assert df.n.min()>=10 and df.bin_count.min()>=6
    for name in ('P21_IP','P21_input'):
        df[name+'_raw'] = df[name]
        df[name] = np.log2(df[name]+0.01)
    df['P21ratio'] = np.log2((df.P21_IP_raw+0.01)/(df.P21_input_raw+0.01))
    assert np.isfinite(df[FOCAL+CONTROL]).all().all()
    values = {k:df[[k+str(i) for i in meta.offset]].to_numpy(dtype=float) for k in ['H','M','T']}
    values['S'] = values['M'] + values['H']
    assert (values['S']>0).all() and np.max(values['S']-values['T']) < 1e-4
    # S is positive in every library at every included bin. No offset is used in F.
    values['F'] = np.divide(values['H'],values['S'])*100
    for m in MARKS:
        assert np.isfinite(values[m]).all() and values[m].min() >= 0 and values[m].max() <= 100.0001
    return df, meta, ids, pairs, values


def selection(rows, score, shared=False):
    """Sort both directions. Break ties by the original position in each file."""
    g = rows.groupby('gene')[score]
    mean = g.mean()
    fifth = len(mean)//5
    extreme = [mean.nlargest(fifth),mean.nsmallest(fifth)]
    assert extreme[0].min()>extreme[1].max()
    selected = np.concatenate([tail.index for tail in extreme]) if shared else mean.index.to_numpy()
    eligible = rows.gene.isin(selected)
    size = g.transform('size')
    k = size//5
    weights = {}
    for j,tail in enumerate(['high','low']):
        order = rows.sort_values(score,ascending=bool(j),kind='stable')
        order_in_gene = order.groupby('gene').cumcount().reindex(rows.index)
        within = (order_in_gene<k) & eligible
        between = rows.gene.isin(extreme[j].index)
        weights['within',tail] = within/k/len(selected)
        weights['between',tail] = between/size/fifth
        assert np.isclose(weights['within',tail].sum(),1) and np.isclose(weights['between',tail].sum(),1)
    for level in ['within','between']:
        high,low = weights[level,'high'],weights[level,'low']
        assert (high*low==0).all()
        weights[level,'contrast'] = high-low
    high_groups = rows.loc[weights['within','high']>0].groupby('gene')[score].min()
    low_groups = rows.loc[weights['within','low']>0].groupby('gene')[score].max()
    assert (high_groups>low_groups).all()
    # Recover least-squares coefficients by pseudoinverse on the distinct genes
    # or by weighted, gene-centered exposure among all their positions.
    X = np.column_stack([np.ones(len(selected)),mean.reindex(selected)])
    leverage = pd.Series(np.linalg.pinv(X)[1], index=selected)
    weights['between','slope'] = rows.gene.map(leverage).fillna(0)/size
    normalized = (rows[score] - g.transform('mean')) * eligible / np.sqrt(size)
    weights['within','slope'] = pd.Series(np.linalg.pinv(normalized.to_numpy()[:,None])[0],
                                         index=rows.index) / np.sqrt(size)
    for stat in ['slope','contrast']:
        weights['within_minus_between',stat] = weights['within',stat]-weights['between',stat]
    return weights


def transport(control, signed):
    """Integrate positive and negative gaps between weighted quantiles."""
    def intervals(side):
        keep = side > 0
        x, p = control[keep], side[keep]
        order = np.argsort(x)
        stop = np.cumsum(p[order])
        return x[order], stop/stop[-1]
    hi, a = intervals(signed)
    lo, b = intervals(-signed)
    edges = np.union1d(np.r_[0.,a], b)
    width = np.diff(edges)
    # Right endpoints choose the observations on each (left,right] interval.
    gap = hi[np.searchsorted(a,edges[1:])] - lo[np.searchsorted(b,edges[1:])]
    neg = width @ np.minimum(gap,0)
    pos = width @ np.maximum(gap,0)
    assert abs(neg+pos - np.average(control,weights=np.maximum(0,signed))
               + np.average(control,weights=np.maximum(0,-signed)))<2e-9
    return neg,pos


def test_transport():
    # Discrete example with reversals, ties, different weights and unequally many bins.
    a = np.array([1.,3.,6.,0.,3.,5.,9.])
    p = np.array([.2,.4,.4,-.1,-.4,-.3,-.2])
    qmin,qmax = transport(a,p)
    distance = wasserstein_distance(a[:3],a[3:],p[:3],-p[3:])
    np.testing.assert_allclose(qmax-qmin,distance,atol=1e-12)
    # Exhaust all slope-0/1 piecewise-linear functions on these six distinct values.
    support, rev = np.unique(a,return_inverse=True)
    results = [np.r_[0,np.cumsum(np.diff(support)*bits)][rev] @ p
               for bits in np.ndindex((2,)*(len(support)-1))]
    np.testing.assert_allclose([qmin,qmax],[min(results),max(results)],atol=1e-12)
    print('Transport test with all slopes on a small example:',qmin,qmax)


def chemical_terms(y, pairs):
    out = {}
    for age, links in pairs.items():
        old, new = links.T
        # Change S first or F first, then average the two decompositions.
        h = y['H']
        switch_sum = y['S'][:,new] * y['F'][:,old]/100
        switch_share = y['S'][:,old] * y['F'][:,new]/100
        d_sum = ((switch_sum-h[:,old]) + (h[:,new]-switch_share)).mean(1)*.5
        d_share = ((switch_share-h[:,old]) + (h[:,new]-switch_sum)).mean(1)*.5
        out[age] = np.column_stack([d_sum,d_share])
    out['interaction'] = out['adult']-out['P12']
    return out


def uncertainty(x, meta, ids, pairs):
    """Use orthogonality of the P12 sex and genotype contrasts in the balanced design."""
    v = x[meta.stage=='P12']
    u = meta.loc[meta.stage=='P12']
    sex = 2*(u.sex.to_numpy()=='male').astype(int)-1
    genotype = 2*(u.condition.to_numpy()=='mutant').astype(int)-1
    early = 2*np.mean(v*genotype)
    residual = v-v.mean()-sex*np.mean(sex*v)-genotype*early/2
    # Four libraries per genotype. With orthogonal sex contrasts, Var(mut-control)
    # is residual variance times (1/4 + 1/4). The adult test has four strata.
    var_e = residual@residual / 5 / 2
    d = x[pairs['adult'][:,1]]-x[pairs['adult'][:,0]]
    late = d.mean()
    var_l = np.sum((d-late)**2)/12
    variances = [var_e,var_l,var_e+var_l]
    dfs = [5,3,1/((var_e/variances[2])**2/5+(var_l/variances[2])**2/3)]
    results = {}
    for age,e,var,df in zip(STAGES,[early,late,late-early],variances,dfs,strict=True):
        if age!='interaction':
            check = x[ids[age,'mutant']].mean()-x[ids[age,'control']].mean()
            assert abs(e-check)<1e-9
        l,h = t.interval(.95,df,loc=e,scale=np.sqrt(var))
        results[age] = dict(estimate=e,sample_lo=l,sample_hi=h,df=df)
    return results


def check(expected, observed, keys, fields, label, tol=2e-8):
    m = observed.merge(expected, on=keys,how='outer',indicator=True, validate='1:1')
    assert (m._merge=='both').all(),m.loc[m._merge!='both',keys].head()
    diffs = []
    for col in fields:
        a,b = m[col+'_x'],m[col+'_y']
        np.testing.assert_allclose(a,b,rtol=0,atol=tol,equal_nan=True,err_msg=label+' '+col)
        diffs.append([label,col,a.count(),(a-b).abs().max()])
    return diffs


def calculate(df, meta, ids, pairs, y):
    terms = chemical_terms(y,pairs)
    change, levels, limits, masks = [],[],[],[]
    for scope, subset in [('all',df),('shared',df),('many_CGs',df[df.n>=25]),
                          ('interior',df[np.exp(df.log_tss)>=20000]),('long',df[df.bin_count>=20])]:
        rows = subset[subset.groupby('gene').start.transform('size')>=6]
        pos = rows.index.to_numpy()
        for ref in FOCAL + (CONTROL if scope=='all' else []):
            print(scope,ref,len(rows),rows.gene.nunique(),flush=True)
            weights = selection(rows,ref,scope=='shared')
            if scope=='all':
                masks.append(rows[COORD].assign(reference=ref,
                        within=weights['within','contrast'],between=weights['between','contrast']))
            for (level,stat),w in weights.items():
                active = w!=0
                key = dict(scope=scope,reference=ref,scale=level,statistic=stat,
                           bins=active.sum(),genes=rows.gene[active].nunique())
                z = w.to_numpy()
                for m in MARKS:
                    key['mark'] = m
                    x = y[m][pos]
                    scores = z @ x
                    for sid,score in zip(meta.sample_id,scores,strict=True):
                        levels.append(dict(**key,sample_id=sid,level=score))
                    for age,stats in uncertainty(scores,meta,ids,pairs).items():
                        add = {}
                        if m=='H':
                            a,f = z @ terms[age][pos]
                            assert abs(a+f-stats['estimate'])<1e-10
                            add = dict(amount=a,composition=f)
                        change.append(dict(**key,stage=age,**stats,**add))
                    if m not in ('H','T','F') or stat!='contrast' or level=='within_minus_between':
                        continue
                    for age in ('P12','adult'):
                        controls = x[:,ids[age,'control']]
                        mutants = scores[ids[age,'mutant']]
                        lo,hi = transport(controls.mean(1),z)
                        b = np.array([transport(c,z) for c in controls.T])
                        fields = {f'{name}_{i+1}':v for name,col in zip(('low','high'),b.T)
                                  for i,v in enumerate(col)}
                        limits.append(dict(**key,stage=age,control=scores[ids[age,'control']].mean(),
                                mutant=mutants.mean(),mut_min=mutants.min(),mut_max=mutants.max(),
                                pooled_low=lo,pooled_high=hi,min_low=b[:,0].min(),max_high=b[:,1].max(),
                                low_mean=b[:,0].mean(),high_mean=b[:,1].mean(),**fields))
    return pd.DataFrame(change),pd.DataFrame(levels),pd.DataFrame(limits),pd.concat(masks)


def main():
    print(' '.join(sys.argv))
    print('Python', platform.python_version(),'numpy',np.__version__,'pandas',pd.__version__,
          'pyarrow',pa.__version__,'scipy',scipy.__version__)
    files = [LIBRARIES]+[SOURCE/k for k in ['grid.parquet','scale_input.parquet','secondary.parquet',
                       'scale_weights.parquet','scale_libraries.tsv.gz','scale_change.tsv','scale_bounds.tsv']]
    save(pd.DataFrame([(p.relative_to(ROOT),hashlib.sha256(p.read_bytes()).hexdigest()) for p in files],
                      columns=['file','sha256']), 'inputs.tsv')
    test_transport()
    change, levels, limits, masks = calculate(*data())
    def expected(name):
        p = SOURCE / name
        frame = pd.read_parquet(p) if p.suffix=='.parquet' else pd.read_table(p)
        return frame.loc[frame.reference.isin(FOCAL+CONTROL)].copy()
    tests = check(expected('scale_weights.parquet'),masks,COORD+['reference'],['within','between'],'weights',1e-13)
    tests += check(expected('scale_libraries.tsv.gz'),levels,SCOPE+['sample_id'],['level'],'levels')
    tests += check(expected('scale_change.tsv'),change,SCOPE+['stage'],
                   ['estimate','sample_lo','sample_hi','df','amount','composition'],'changes')
    tests += check(expected('scale_bounds.tsv'),limits,SCOPE+['stage'],
                   [k for k in limits if k not in SCOPE+['stage']],'bounds')
    report = pd.DataFrame(tests,columns=['table','measure','values','max_absolute_error'])
    print(report.to_string(index=False))
    save(report,'agreement.tsv')
    save(change,'effects.tsv')
    save(limits,'ranges.tsv')
    save(levels.loc[(levels.scope=='all') & (levels.statistic=='contrast')],'pools.tsv')
    print('Verified',len(masks),'bin assignments,',len(levels),'library values,',len(change),'effects,',len(limits),'ranges.')


if __name__=='__main__':
    main()
