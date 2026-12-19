# research/reviews/opus_audit/atac_counts/code/region_background.py
"""Does the genotype shift in clustered ATAC calls extend to the surrounding non-peak DNA?

A copy-number gain, transgene-derived DNA or a mappability difference from a segregating strain block would
move background (non-peak) fragments as well as peaks; a regulatory change should move peaks only.
For every 2 Mb bin: log2 mutant/control ratio of MAPQ>=15 fragments in 10 kb bins that overlap no
consensus peak (fullpeak universe, +-5 kb), each library scaled by its own genome-wide non-peak total,
computed separately for the two collection dates and averaged. Compared with the bin's median lab peak Fold.
Inputs: results/counts_bins10k_q15.tsv.gz, results/universe_fullpeak_autosomal.tsv.gz, results/regional_bins_2Mb.tsv
"""
from pathlib import Path
import numpy as np, pandas as pd

R = Path(__file__).resolve().parents[1] / 'results'
LIBS = [f'ATAC{g}{i}' for g in ('ctrl', 'mut') for i in range(1, 7)]
DATE = {l: ('250310' if l[-1] in '123' else '250731') for l in LIBS}
b = pd.read_csv(R / 'counts_bins10k_q15.tsv.gz', sep='\t')
AUTO = [f'chr{i}' for i in range(1, 20)]
lens = {c: int(n) for c, n in (l.split()[:2] for l in open('/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.chrom.sizes')) if c in AUTO}
meta = pd.concat([pd.DataFrame(dict(chr=c, start=np.arange(0, lens[c], 10000))) for c in AUTO], ignore_index=True)
assert len(meta) == len(b)
b = pd.concat([meta, b], axis=1)
u = pd.read_csv(R / 'universe_fullpeak_autosomal.tsv.gz', sep='\t')
# mark bins within 5 kb of any consensus peak
near = np.zeros(len(b), bool)
for c, g in u.groupby('chr'):
    idx = np.where(b.chr.values == c)[0]; st = b.start.values[idx]
    lo = np.searchsorted(st, (g.start.values - 1 - 5000) // 10000 * 10000, 'left')
    hi = np.searchsorted(st, (g.end.values + 5000) // 10000 * 10000, 'right')
    for a, z in zip(lo, hi): near[idx[a:z]] = True
b['bg'] = ~near
bg = b[b.bg].copy()
tot = bg[LIBS].sum()
bg['mb2'] = bg.start // 2_000_000
agg = bg.groupby(['chr', 'mb2'])[LIBS].sum()
nb = bg.groupby(['chr', 'mb2']).size().rename('n_bg_bins')
frac = agg / tot
lr = {}
for dt in ('250310', '250731'):
    c = [l for l in LIBS if DATE[l] == dt and 'ctrl' in l]; m = [l for l in LIBS if DATE[l] == dt and 'mut' in l]
    lr[dt] = np.log2((frac[m].sum(axis=1) + 1e-9) / (frac[c].sum(axis=1) + 1e-9))
res = pd.DataFrame({'bg_log2_mut_ctrl_250310': lr['250310'], 'bg_log2_mut_ctrl_250731': lr['250731']})
res['bg_log2_mean'] = res.mean(axis=1)
res['bg_frags'] = agg.sum(axis=1); res = res.join(nb).reset_index()
res = res[(res.n_bg_bins >= 20) & (res.bg_frags >= 2000)]
sd = res.bg_log2_mean.std(); mu = res.bg_log2_mean.mean()
res['bg_z'] = (res.bg_log2_mean - mu) / sd
reg = pd.read_csv(R / 'regional_bins_2Mb.tsv', sep='\t')
reg['mb2'] = (reg.start_Mb / 2).astype(int)
m = reg.merge(res, left_on=['Peak_Chr', 'mb2'], right_on=['chr', 'mb2'], how='left')
m.to_csv(R / 'regional_bins_2Mb_with_background.tsv', sep='\t', index=False)
print(f'background 2 Mb bins: {len(res)}; mean log2 {mu:.4f}, SD {sd:.4f}; |z|>4: {(res.bg_z.abs()>4).sum()}')
print('correlation of bin median peak Fold with background log2 (bins with both):',
      round(m[['med', 'bg_log2_mean']].dropna().corr().iloc[0, 1], 3))
cols = ['Peak_Chr', 'start_Mb', 'n', 'med', 'up', 'dn', 'perm_q', 'bg_log2_250310' if False else 'bg_log2_mut_ctrl_250310', 'bg_log2_mut_ctrl_250731', 'bg_z']
print('top 15 peak-shifted bins:\n' + m.head(15)[cols].round(3).to_string(index=False))
print('bottom 8:\n' + m.tail(8)[cols].round(3).to_string(index=False))
print('background outliers |z|>4:\n' + res[res.bg_z.abs() > 4].sort_values('bg_z')[['chr', 'mb2', 'n_bg_bins', 'bg_log2_mut_ctrl_250310', 'bg_log2_mut_ctrl_250731', 'bg_z']].round(3).to_string(index=False))
