# research/reviews/opus_audit/gst_runs/verify/code/v_g4_partial_nulls.py
"""Follow-up to v_g4_age.py: is the within-260404 replication (W on D) more than a shared
peak-strength trend? Compare observed and within-run null slopes after partialling strength.
Strength proxies (deciles; decile means of W and D removed before the slope):
  p90      log2 mean of the same-genotype P90 pair (adult libraries; in neither W nor D)
  othergen log2 mean of all 15 libraries of the OTHER genotype at the overlapping window
           (other animals, 8 adult / 7 young), matched by >=1 bp overlap (max-overlap window)
  otheryoung log2 mean of the 7 young libraries of the other genotype
Regions: mean of all 15 same-genotype libraries >= 10 (auditor filter). Pseudocount 1.
Nulls: one library vs two same-age peers within 250917 or 260226; D rebuilt without them.
"""
import itertools
import numpy as np, pandas as pd, bioframe as bf

DPA = '/data2/rs_256/workdir/DPA/MeCP2'
OUT = '/data2/codex/research/reviews/opus_audit/gst_runs/verify/results'

def groups(g):
    s = g
    p90 = ['P90ctrl1', 'P90ctrl2'] if g == 'ctrl' else ['P90_mut1', 'P90_mut2']
    return dict(p90=p90, a917=[f'adult_{s}{i}' for i in range(1, 6)], a404=[f'adult_{s}6'],
                p13=[f'P13_{s}{i}' for i in range(1, 6)], p12=[f'P12_{s}{i}' for i in range(1, 3)])

def lr(x, a, b, pc=1):
    return np.log2(x[a].mean(1) + pc) - np.log2(x[b].mean(1) + pc)

def partial_slope(D, W, S):
    dec = pd.qcut(S, 10, labels=False, duplicates='drop')
    Dr = D - D.groupby(dec).transform('mean'); Wr = W - W.groupby(dec).transform('mean')
    b = np.polyfit(Dr, Wr, 1)[0]; r = np.corrcoef(Dr, Wr)[0, 1]
    p = D > 1
    base = (W > 0).groupby(dec).mean().reindex(dec[p]).values.mean()
    return b, r, float((W[p] > 0).mean()), float(base), int(p.sum())

N = {g: pd.read_csv(f'{DPA}/MeCP2_{g}_adultvsyoung/MeCP2_{g}_adultvsyoung_normalized_counts.csv', index_col=0) for g in ['ctrl', 'mut']}
rows = []
for g, o in [('ctrl', 'mut'), ('mut', 'ctrl')]:
    n, G, Go = N[g], groups(g), groups(o)
    cols = sum(G.values(), []); ocols = sum(Go.values(), [])
    filt = n[cols].mean(1) >= 10
    x = n.loc[filt].reset_index(drop=True)
    # other-genotype strength by overlap
    a = x[['seqnames', 'start', 'end']].rename(columns={'seqnames': 'chrom'})
    ob = N[o].rename(columns={'seqnames': 'chrom'}).reset_index(drop=True)
    ob['s_all'] = np.log2(ob[ocols].mean(1) + 1); ob['s_young'] = np.log2(ob[Go['p13'] + Go['p12']].mean(1) + 1)
    ov = bf.overlap(a, ob[['chrom', 'start', 'end', 's_all', 's_young']], how='left', return_overlap=True, return_index=True, suffixes=('', '_o'))
    ov['olen'] = ov.overlap_end - ov.overlap_start
    ov = ov.sort_values('olen', ascending=False).drop_duplicates('index').set_index('index').sort_index()
    S = {'p90': np.log2(x[G['p90']].mean(1) + 1), 'othergen': ov['s_all_o'], 'otheryoung': ov['s_young_o']}
    matched = ov['s_all_o'].notna()
    print(f'[{g}] regions {len(x)}; matched to other genotype {int(matched.sum())}')
    D_obs, W_obs = lr(x, G['a917'], G['p13']), lr(x, G['a404'], G['p12'])
    for sname, Sv in S.items():
        m = Sv.notna().values
        b, r, wp, base, nd = partial_slope(D_obs[m].reset_index(drop=True), W_obs[m].reset_index(drop=True), Sv[m].reset_index(drop=True))
        b0 = np.polyfit(D_obs[m], W_obs[m], 1)[0]
        nb = []
        for run, ages in [('250917', G['a917']), ('260226', G['p13'])]:
            for one in ages:
                rest = [q for q in ages if q != one]
                for pair in itertools.combinations(rest, 2):
                    excl = {one, *pair}
                    Dn = lr(x, [q for q in G['a917'] if q not in excl], [q for q in G['p13'] if q not in excl])[m].reset_index(drop=True)
                    Wn = lr(x, [one], list(pair))[m].reset_index(drop=True)
                    # orient the null so a 260226 single library plays the 'young' role: W' = pair - one
                    if run == '260226':
                        Wn = -Wn
                    nb.append(partial_slope(Dn, Wn, Sv[m].reset_index(drop=True))[:2])
        nb = np.array(nb)
        rows.append(dict(genotype=g, strength=sname, n=int(m.sum()), raw_slope=b0, partial_slope=b, partial_r=r,
                         null_partial_slope_min=nb[:, 0].min(), null_partial_slope_max=nb[:, 0].max(),
                         null_partial_slope_median=np.median(nb[:, 0]), null_partial_r_max=nb[:, 1].max(),
                         n_D_gt1=nd, W_pos_at_D_gt1=wp, strength_matched_baseline=base))
r = pd.DataFrame(rows)
print(r.round(3).to_string(index=False))
r.to_csv(f'{OUT}/v_g4_partial_nulls.tsv', sep='\t', index=False)
