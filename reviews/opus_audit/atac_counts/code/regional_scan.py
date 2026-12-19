# research/reviews/opus_audit/atac_counts/code/regional_scan.py
"""Genome-wide scan for regional clusters of same-direction ATAC calls (possible genotype-linked
copy-number, transgene or strain-background effects) in the lab's fullpeak DiffBind table.

For each 2 Mb bin (and 1 Mb, sensitivity) with >=10 consensus peaks: median lab Fold, number up/down (FDR<0.05).
Unusualness: (a) z-score of the bin median Fold against all bins; (b) permutation p for the bin median
(medians of n peak Folds drawn at random from the whole table, 20,000 draws per bin size n, two-sided), BH over bins.
Also tabulates calls inside the three lab Cre-artifact windows and the top-ranked calls.
Read-only inputs; writes results/regional_bins_{2,1}Mb.tsv and results/cre_windows.tsv.
"""
from pathlib import Path
import numpy as np, pandas as pd
from statsmodels.stats.multitest import multipletests

R = Path(__file__).resolve().parents[1] / 'results'
FULL = '/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt'
CRE = '/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed'
rng = np.random.default_rng(20261219)

d = pd.read_csv(FULL, sep='\t')
d['sig'] = d.FDR < 0.05; d['up'] = d.sig & (d.Fold > 0); d['dn'] = d.sig & (d.Fold < 0)
allf = d.Fold.values
for size in (2_000_000, 1_000_000):
    d['bin'] = d.Peak_Start // size
    g = d.groupby(['Peak_Chr', 'bin']).agg(n=('Fold', 'size'), med=('Fold', 'median'), up=('up', 'sum'), dn=('dn', 'sum')).reset_index()
    g = g[g.n >= 10].copy()
    # permutation null for the median of n random peaks
    pv = []
    cache = {}
    for n, m in zip(g.n, g.med):
        if n not in cache:
            # draws with replacement from all 75,867 peak Folds (population >> n); 20,000 draws (5,000 when n >= 400)
            cache[n] = np.median(rng.choice(allf, size=(20000 if n < 400 else 5000, n), replace=True), axis=1)
        null = cache[n]; c = np.median(allf)
        pv.append((np.sum(np.abs(null - c) >= abs(m - c)) + 1) / (len(null) + 1))
    g['perm_p'] = pv
    g['perm_q'] = multipletests(g.perm_p, method='fdr_bh')[1]
    g['z_med'] = (g.med - g.med.mean()) / g.med.std()
    g['start_Mb'] = g.bin * size / 1e6
    g = g.sort_values('med', ascending=False)
    g.to_csv(R / f'regional_bins_{size//1_000_000}Mb.tsv', sep='\t', index=False)
    print(f'== {size//1_000_000} Mb bins with >=10 peaks: {len(g)}; bins with BH q<0.05: {(g.perm_q<0.05).sum()} '
          f'(positive median {(g[g.perm_q<0.05].med>0).sum()}, negative {(g[g.perm_q<0.05].med<0).sum()})')
    print(g.head(15)[['Peak_Chr', 'start_Mb', 'n', 'med', 'up', 'dn', 'z_med', 'perm_p', 'perm_q']].to_string(index=False))
    print(g.tail(8)[['Peak_Chr', 'start_Mb', 'n', 'med', 'up', 'dn', 'z_med', 'perm_p', 'perm_q']].to_string(index=False))
    sigb = g[g.perm_q < 0.05]
    inb = d.merge(sigb[['Peak_Chr', 'bin']], on=['Peak_Chr', 'bin'])
    print(f'calls inside BH-significant bins: up {int(inb.up.sum())}, down {int(inb.dn.sum())} '
          f'(of {int(d.up.sum())} up and {int(d.dn.sum())} down)')

cre = pd.read_csv(CRE, sep='\t', header=None, comment='#')
rows = []
for c, s, e, name in cre.itertuples(index=False):
    x = d[(d.Peak_Chr == c) & (d.Peak_End > s) & (d.Peak_Start < e)]
    rows.append(dict(window=name, chr=c, start=s, end=e, peaks=len(x), up=int(x.up.sum()), down=int(x.dn.sum()),
                     median_fold=round(float(x.Fold.median()), 3) if len(x) else np.nan))
cw = pd.DataFrame(rows); cw.to_csv(R / 'cre_windows.tsv', sep='\t', index=False)
print(cw.to_string(index=False))
top = d.sort_values('FDR').head(100)
top[['Peak_Chr', 'Peak_Start', 'Peak_End', 'Conc_ctrl', 'Conc_mut', 'Fold', 'FDR']].to_csv(R / 'top100_calls.tsv', sep='\t', index=False)
print('top-100 calls by chromosome:', top.Peak_Chr.value_counts().to_dict())
