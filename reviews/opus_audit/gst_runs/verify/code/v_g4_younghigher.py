# research/reviews/opus_audit/gst_runs/verify/code/v_g4_younghigher.py
"""G4: young-higher replication within 260404 (auditor: 85.5% of 849 ctrl; 66.7% of 342 mut at D < -1),
with the P90-strength-decile-matched baseline (fraction of W<0 among all regions in the same decile)."""
import numpy as np, pandas as pd
DPA = '/data2/rs_256/workdir/DPA/MeCP2'
for g in ['ctrl', 'mut']:
    n = pd.read_csv(f'{DPA}/MeCP2_{g}_adultvsyoung/MeCP2_{g}_adultvsyoung_normalized_counts.csv', index_col=0)
    p90 = ['P90ctrl1', 'P90ctrl2'] if g == 'ctrl' else ['P90_mut1', 'P90_mut2']
    a917 = [f'adult_{g}{i}' for i in range(1, 6)]; p13 = [f'P13_{g}{i}' for i in range(1, 6)]
    x = n[n.columns[5:]]; f = x.mean(1) >= 10; x = x[f]
    lr = lambda a, b: np.log2(x[a].mean(1) + 1) - np.log2(x[b].mean(1) + 1)
    D = lr(a917, p13); W = lr([f'adult_{g}6'], [f'P12_{g}1', f'P12_{g}2'])
    dec = pd.qcut(np.log2(x[p90].mean(1) + 1), 10, labels=False)
    for thr in [1, 2]:
        p = D < -thr
        base = (W < 0).groupby(dec).mean().reindex(dec[p]).values.mean()
        print(f'[{g}] D < -{thr}: n {int(p.sum())}, W<0 {int((W[p]<0).sum())} ({(W[p]<0).mean():.3f}); strength-matched baseline {base:.3f}; overall W<0 {(W<0).mean():.3f}')
