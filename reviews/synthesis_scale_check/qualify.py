# reviews/synthesis_scale_check/qualify.py
"""Limited diagnostics for the interpretation of the adult high-minus-low contrasts."""
import hashlib
import sys

import numpy as np
import pandas as pd
from scipy.stats import t

from verify import FOCAL, SOURCE, data, save, selection, transport


def intervals(point, omissions):
    radius = t.ppf(.975,len(omissions)-1)*np.std(omissions)*np.sqrt(len(omissions)-1)
    return point-radius,point+radius


def top_fifth(df, meta, pairs, h):
    # First compute adult mutant minus control per bin and stratum.
    a,b = pairs['adult'].T
    columns = [meta.sex.iloc[u][0].upper()+str(meta.batch.iloc[u]) for u in a]
    assert columns == ['F1','F2','M1','M2']
    dx = pd.DataFrame(h[:,b]-h[:,a],columns=columns)
    ranked = df[['gene','ac20','chrom']].join(dx).sort_values(['gene','ac20','chrom'],kind='stable')
    ranked['n'] = ranked.groupby('gene').gene.transform('size')
    ranked['rank'] = ranked.groupby('gene').cumcount()
    high = ranked[ranked['rank'] >= ranked.n-ranked.n//5]
    low = ranked[ranked['rank'] < ranked.n//5]
    assert (high.groupby('gene').ac20.min()>low.groupby('gene').ac20.max()).all()
    z = high.groupby('gene')[columns].mean()-low.groupby('gene')[columns].mean()
    z['effect'] = z.mean(axis=1)
    z['batch1'] = (z.F1+z.M1)/2
    z['batch2'] = (z.F2+z.M2)/2
    z['ac20'] = ranked.groupby('gene').ac20.mean()
    z['chrom'] = ranked.groupby('gene').chrom.first()
    z['bins'] = ranked.groupby('gene').size()
    z['tail_bins'] = high.groupby('gene').size()
    z = z.sort_values('ac20',ascending=False)
    split = len(z)//5
    assert z.iloc[split-1].ac20 > z.iloc[split].ac20
    save(z.iloc[:split].reset_index(),'top_genes.tsv')
    out = []
    for name,sub in [('all',z),('top',z.iloc[:split]),('remaining',z.iloc[split:])]:
        y = sub.effect
        both = sub[['batch1','batch2']]
        labs = sub[columns].mean()
        m = y.mean()
        lo,hi = intervals(m,[sub.loc[sub.chrom!=c,'effect'].mean() for c in sub.chrom.unique()])
        rad = t.ppf(.975,3)*labs.std()/2
        out.append(dict(group=name,genes=len(sub),bins=sub.bins.sum(),bins_per_tail=sub.tail_bins.sum(),
                        mean=m,median=y.median(),lo=lo,hi=hi,pool_lo=m-rad,pool_hi=m+rad,
                        positive=(y>0).sum(),negative=(y<0).sum(),
                        both_pos=both.gt(0).all(axis=1).sum(),both_neg=both.lt(0).all(axis=1).sum(),
                        **labs.to_dict()))
    tab = pd.DataFrame(out)
    assert np.isclose((tab.genes.iloc[1:]*tab['mean'].iloc[1:]).sum()/len(z),z.effect.mean())
    target = SOURCE/'scale_fifths.tsv'
    print(target.name,hashlib.sha256(target.read_bytes()).hexdigest())
    ref = pd.read_table(target).query("gene_rank=='ac20' and local=='ac20' and mass=='equal' and mark=='H' and stage=='adult' and fifth in [0,5]").sort_values('fifth')
    compare = tab.columns.difference(['group','bins_per_tail'])
    np.testing.assert_allclose(tab.iloc[:2][compare],ref[compare],atol=1e-10,rtol=0)
    print(tab.to_string(index=False))
    save(tab,'top_summary.tsv')


def within_ranges(df, control, mutant):
    # A separate monotone function per gene permits a larger range than one
    # shared by all genes. In each gene the tail weights are equal, so the
    # optimal quantile coupling simply pairs the two sorted tails.
    rows, blocks = [], []
    for ref, offset in [('ac20',None),('P21ratio',.01),('P21ratio',.001),('P21ratio',.05)]:
        if ref=='P21ratio':
            df[ref] = np.log2((df.P21_IP_raw+offset)/(df.P21_input_raw+offset))
        w = selection(df,ref)['within','contrast']
        z = w.to_numpy()
        def get_values(x):
            q = df.loc[x,['gene','chrom']].assign(ctrl=control[x])
            return q.sort_values(['gene','ctrl']).reset_index(drop=True)
        hi,lo = get_values(w>0),get_values(w<0)
        assert hi.gene.equals(lo.gene)
        gap = hi.ctrl-lo.ctrl
        by_gene = gap.groupby(hi.gene).mean()
        ceiling = gap.clip(lower=0).groupby(hi.gene).mean().mean()
        floor = gap.clip(upper=0).groupby(hi.gene).mean().mean()
        generic_low,generic_high = transport(control,z)
        c = control@z
        m = mutant@z
        assert abs(c-by_gene.mean())<1e-10 and abs(c-ceiling-floor)<1e-10
        assert generic_high<=ceiling+1e-10 and generic_low>=floor-1e-10
        key = dict(reference=ref,offset=offset)
        for chrom in sorted(df.chrom.unique()):
            take = df.chrom!=chrom
            reduced = z*take.to_numpy()
            reduced /= reduced[reduced>0].sum()
            _,upper = transport(control,reduced)
            cm = control@reduced
            mm = mutant@reduced
            blocks.append(dict(**key,omitted=chrom,control=cm,mutant=mm,shift=mm-cm,
                               upper=upper,excess=mm-upper))
        d = pd.DataFrame(blocks[-19:])
        effect_lo,effect_hi = intervals(m-c,d['shift'])
        lower,upper = intervals(m-generic_high,d.excess)
        rows.append(dict(**key,control=c,mutant=m,shift=m-c,shift_lo=effect_lo,shift_hi=effect_hi,
                         low=generic_low,high=generic_high,excess=m-generic_high,
                         excess_lo=lower,excess_hi=upper,min_omit=d.excess.min(),max_omit=d.excess.max(),
                         variable_min=floor,variable_max=ceiling,
                         variable_affine_max=by_gene.clip(lower=0).mean()))
    tab = pd.DataFrame(rows)
    save(tab,'within_range.tsv')
    save(pd.DataFrame(blocks),'chromosome.tsv')
    print(tab.to_string(index=False))


def mixture(df, ids, y):
    # Necessary condition only. A strictly two-class mixture with DNA fraction
    # p in control and p+delta in mutant would have to reproduce each aggregate
    # category by a convex combination of two fixed nonnegative class means.
    arms = []
    for ref in FOCAL:
        weights = selection(df,ref)
        for level in ['between','within']:
            for tail in ['high','low']:
                w = weights[level,tail].to_numpy()
                h = w@y['H']
                m = w@y['M']
                for name,xc in [('H',h),('M',m),('other',100-h-m)]:
                    c = xc[ids['adult','control']].mean()
                    v = xc[ids['adult','mutant']].mean()
                    arms.append(dict(reference=ref,scale=level,tail=tail,category=name,
                                     control=c,mutant=v,delta=v-c,ratio=c/abs(v-c)))
    table = pd.DataFrame(arms)
    save(table,'mixture_arms.tsv')
    limits = []
    for ref in FOCAL+['both']:
        subset = table if ref=='both' else table[table.reference==ref]
        a = subset.loc[subset.delta>0,'ratio'].min()
        b = subset.loc[subset.delta<0,'ratio'].min()
        bound = 1/(a+b)
        p = a*bound
        assert 0 <= p <= 1-bound
        # A sanity check at the limiting intersection in aggregate space alone.
        c0 = subset.control - p*subset.delta/bound
        c1 = subset.control + (1-p)*subset.delta/bound
        assert min(c0.min(),c1.min())>=-1e-9 and max(c0.max(),c1.max())<=100+1e-9
        assert np.max(np.abs(subset.mutant-((1-p-bound)*c0+(p+bound)*c1)))<1e-9
        limits.append(dict(reference=ref,min_positive_ratio=a,min_negative_ratio=b,
                            required_shift_points=100*bound))
    save(pd.DataFrame(limits),'mixture_limits.tsv')
    print(pd.DataFrame(limits).to_string(index=False))


def main():
    print(' '.join(sys.argv))
    df,meta,ids,pairs,y = data()
    top_fifth(df,meta,pairs,y['H'])
    mixture(df,ids,y)
    c,m = [y['H'][:,ids['adult',k]].mean(1) for k in ['control','mutant']]
    within_ranges(df.copy(),c,m)


if __name__=='__main__':
    main()
