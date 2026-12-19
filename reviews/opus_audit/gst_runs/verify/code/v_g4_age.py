# research/reviews/opus_audit/gst_runs/verify/code/v_g4_age.py
"""Independent check of finding G4 (MeCP2-GST age contrasts vs sequencing run).
Inputs: lab DiffBind exports MeCP2_{ctrl,mut}_adultvsyoung (results + normalized counts).
Column -> run mapping is taken from the export column names plus the 260404 BAM names
(adult_ctrl6/mut6 -> 260404; checked separately by read counting in v_g4_mapping.py).
1. Lab call counts and direction (lab Fold = Conc_young - Conc_adult).
2. Raw counts recovered as normalized / per-column factor (factor = smallest positive value),
   with an integrality check.
3. D = 250917 adult (5) vs 260226 P13 (5); W = 260404 adult (1) vs 260404 P12 (2):
   log2((mean+pc)/(mean+pc)). Slope of W on D, r, sign agreement at D>1 / D>2,
   under several filters and pseudocounts.
4. Adversarial: peak-strength confound. Strength S = log2(mean of the P90 pair + 1), libraries
   in neither W nor D. Slope of W on D within deciles of S, and after removing the decile means
   of W and D (partialling S out). Sign agreement at D>1 vs the within-decile baseline.
5. Within-run single-library nulls (one library vs two same-age peers in 250917 or 260226,
   D rebuilt without those three libraries): all 60 per genotype.
6. Noise of P90 pairs vs other within-run pairs (link to S48mut1 / contrast C).
"""
import itertools, sys
import numpy as np, pandas as pd

DPA = '/data2/rs_256/workdir/DPA/MeCP2'
OUT = '/data2/codex/research/reviews/opus_audit/gst_runs/verify/results'

def groups(g):
    s = 'ctrl' if g == 'ctrl' else 'mut'
    p90 = ['P90ctrl1', 'P90ctrl2'] if g == 'ctrl' else ['P90_mut1', 'P90_mut2']
    a917 = [f'adult_{s}{i}' for i in range(1, 6)]
    a404 = [f'adult_{s}6']
    p13 = [f'P13_{s}{i}' for i in range(1, 6)]
    p12 = [f'P12_{s}{i}' for i in range(1, 3)]
    return dict(p90=p90, a917=a917, a404=a404, p13=p13, p12=p12)

def lr(x, a, b, pc):
    return np.log2(x[a].mean(1) + pc) - np.log2(x[b].mean(1) + pc)

def fit(d, w):
    ok = np.isfinite(d) & np.isfinite(w)
    b = np.polyfit(d[ok], w[ok], 1)[0]
    return b, np.corrcoef(d[ok], w[ok])[0, 1]

rows, nulls, strat = [], [], []
for g in ['ctrl', 'mut']:
    res = pd.read_csv(f'{DPA}/MeCP2_{g}_adultvsyoung/MeCP2_{g}_adultvsyoung_diffbind_results.txt', sep='\t')
    n = pd.read_csv(f'{DPA}/MeCP2_{g}_adultvsyoung/MeCP2_{g}_adultvsyoung_normalized_counts.csv', index_col=0)
    G = groups(g)
    cols = sum(G.values(), [])
    assert sorted(cols) == sorted(n.columns[5:]), (cols, list(n.columns))
    # 1. lab calls
    c = res.FDR < .05
    adult_hi, young_hi = int((c & (res.Fold < 0)).sum()), int((c & (res.Fold > 0)).sum())
    print(f'[{g}] rows {len(res)}; lab calls FDR<.05: {int(c.sum())} (adult-higher {adult_hi}, young-higher {young_hi})')
    sgn = np.sign(res.Conc_young - res.Conc_adult) == np.sign(res.Fold)
    print(f'[{g}] sign(Fold)==sign(Conc_young-Conc_adult): {sgn.mean():.4f}; among calls {sgn[c].mean():.4f}')
    # 2. raw counts
    raw = pd.DataFrame(index=n.index)
    for col in cols:
        v = n[col].values; f = v[v > 0].min(); r = v / f
        dev = np.abs(r - np.round(r)).max()
        raw[col] = np.round(r)
        print(f'[{g}] {col}: factor {f:.6f} max deviation from integer {dev:.2e} libsize-equivalent sum {int(np.round(r).sum())}')
    raw.to_csv(f'/data2/codex/work/scratch/opus_audit/gst_runs_verify/raw_{g}.tsv.gz', sep='\t')
    # 3. D and W
    x = n[cols]
    mean_all = x.mean(1); mean_D = x[G['a917'] + G['p13']].mean(1); mean_p90 = x[G['p90']].mean(1)
    for filt_name, filt in [('mean all15 >=10 (auditor)', mean_all >= 10), ('mean D-libs >=10', mean_D >= 10),
                            ('mean P90 >=10', mean_p90 >= 10), ('all regions', mean_all >= 0)]:
        for pc in [1, 0.5, 5]:
            D, W = lr(x, G['a917'], G['p13'], pc), lr(x, G['a404'], G['p12'], pc)
            b, r = fit(D[filt].values, W[filt].values)
            p1, p2 = filt & (D > 1), filt & (D > 2)
            rows.append(dict(genotype=g, filter=filt_name, pseudocount=pc, n=int(filt.sum()), slope=b, r=r,
                             n_D_gt1=int(p1.sum()), W_pos_at_D_gt1=int((W[p1] > 0).sum()),
                             n_D_gt2=int(p2.sum()), W_pos_at_D_gt2=int((W[p2] > 0).sum()),
                             W_pos_baseline=float((W[filt] > 0).mean())))
    # 4. strength confound, auditor filter, pc 1
    filt = mean_all >= 10
    D, W = lr(x, G['a917'], G['p13'], 1)[filt], lr(x, G['a404'], G['p12'], 1)[filt]
    S = np.log2(mean_p90[filt] + 1)
    dec = pd.qcut(S, 10, labels=False)
    Dr = D - D.groupby(dec).transform('mean'); Wr = W - W.groupby(dec).transform('mean')
    b, r = fit(Dr.values, Wr.values)
    print(f'[{g}] partial (strength deciles from P90 pair removed): slope {b:.3f} r {r:.3f}')
    # also strength from all 15 libraries (shares noise with W and D)
    S2 = np.log2(mean_all[filt] + 1); dec2 = pd.qcut(S2, 10, labels=False)
    b2, r2 = fit((D - D.groupby(dec2).transform('mean')).values, (W - W.groupby(dec2).transform('mean')).values)
    print(f'[{g}] partial (strength deciles from all 15 removed): slope {b2:.3f} r {r2:.3f}')
    # trend of W and D on strength
    for k in range(10):
        m = dec == k
        bk, rk = fit(D[m].values, W[m].values)
        p1 = m & (D > 1)
        strat.append(dict(genotype=g, P90_strength_decile=k + 1, n=int(m.sum()), mean_S=float(S[m].mean()),
                          mean_D=float(D[m].mean()), mean_W=float(W[m].mean()), slope=bk, r=rk,
                          n_D_gt1=int(p1.sum()), W_pos_at_D_gt1=float((W[p1] > 0).mean()) if p1.sum() else np.nan,
                          W_pos_decile_baseline=float((W[m] > 0).mean())))
    st = pd.DataFrame([z for z in strat if z['genotype'] == g])
    print(st.round(3).to_string(index=False))
    # matched sign agreement: weighted baseline over D>1 regions by decile
    p1 = D > 1
    base = (W > 0).groupby(dec).mean()
    exp = base.reindex(dec[p1]).values.mean()
    print(f'[{g}] D>1: n {int(p1.sum())}, W>0 {int((W[p1]>0).sum())} ({(W[p1]>0).mean():.3f}); strength-matched baseline {exp:.3f}; overall baseline {(W>0).mean():.3f}')
    rows.append(dict(genotype=g, filter='mean all15>=10, partial P90-strength deciles', pseudocount=1, n=int(filt.sum()), slope=b, r=r,
                     n_D_gt1=int(p1.sum()), W_pos_at_D_gt1=int((W[p1] > 0).sum()), W_pos_baseline=exp))
    # 5. nulls
    for run, ages in [('250917', G['a917']), ('260226', G['p13'])]:
        for one in ages:
            rest = [a for a in ages if a != one]
            for pair in itertools.combinations(rest, 2):
                excl = {one, *pair}
                ad = [a for a in G['a917'] if a not in excl]; yo = [a for a in G['p13'] if a not in excl]
                Dn = lr(x, ad, yo, 1)[filt]; Wn = lr(x, [one], list(pair), 1)[filt]
                # orient: in 260226 the "one" is young; orient null so that one-library is the 'adult' analogue
                bn, rn = fit(Dn.values, Wn.values)
                p = Dn > 1
                nulls.append(dict(genotype=g, run=run, one=one, pair='+'.join(pair), slope=bn, r=rn,
                                  W_pos_at_D_gt1=float((Wn[p] > 0).mean())))
    nn = pd.DataFrame([z for z in nulls if z['genotype'] == g])
    print(f'[{g}] nulls n={len(nn)}: slope range {nn.slope.min():.3f}..{nn.slope.max():.3f} median {nn.slope.median():.3f}; r range {nn.r.min():.3f}..{nn.r.max():.3f}; |slope| max {nn.slope.abs().max():.3f}')
    # 6. pair noise
    for a, b_ in [(G['p90'][0], G['p90'][1]), (G['a917'][0], G['a917'][1]), (G['a917'][2], G['a917'][3]),
                  (G['p13'][0], G['p13'][1]), (G['p12'][0], G['p12'][1])]:
        d = lr(x, [a], [b_], 1)[filt]
        print(f'[{g}] pair SD log2 {a} vs {b_}: {d.std():.3f}')
    # contrast C descriptive
    C = lr(x, G['a917'], G['p90'], 1)[filt]
    print(f'[{g}] C (250917 vs P90) median {C.median():.3f} SD {C.std():.3f}; corr with D {np.corrcoef(C, D)[0,1]:.3f}')

pd.DataFrame(rows).to_csv(f'{OUT}/v_g4_slopes.tsv', sep='\t', index=False)
pd.DataFrame(strat).to_csv(f'{OUT}/v_g4_strength_deciles.tsv', sep='\t', index=False)
pd.DataFrame(nulls).to_csv(f'{OUT}/v_g4_nulls.tsv', sep='\t', index=False)
print(pd.DataFrame(rows).round(3).to_string(index=False))
