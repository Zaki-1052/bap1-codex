# research/reviews/opus_audit/astra_timing/verify/code/vcre.py
"""Do the history-weighted sites include Math1-Cre artifact regions, and does chr6 drive the adult
direct contrast? Uses verify/results/counts.parquet and Astra's all_measured weights."""
import numpy as np, pandas as pd, statsmodels.formula.api as smf
from pathlib import Path
R = Path('/data2/codex/research'); V = R / 'reviews/opus_audit/astra_timing/verify/results'
libs = pd.read_csv(V / 'libraries.tsv', sep='\t'); S = libs['sample'].tolist()
c = pd.read_parquet(V / 'counts.parquet'); c = c[c.panel == 'history'].reset_index(drop=True)
bl = pd.read_csv('/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed', sep='\t', header=None, names=['chrom', 's', 'e', 'name'])
inbl = np.zeros(len(c), bool)
for r in bl.itertuples():
    inbl |= (c.chrom == r.chrom).to_numpy() & (c.center >= r.s - 10000).to_numpy() & (c.center < r.e + 10000).to_numpy()
h = pd.read_parquet(R / 'investigations/nuclear/results/history_weights.parquet'); h = h[h.model == 'all_measured']
n = c[[f'{s}|core' for s in S]].to_numpy(float)
W = {}
for t in ['Frank', 'Zhao']:
    j = c[['chrom', 'center']].merge(h[h.target == t][['chrom', 'center', 'w_high', 'w_low']], how='left', on=['chrom', 'center'], validate='one_to_one').fillna(0)
    W[t] = (j.w_high.to_numpy(), j.w_low.to_numpy())
def direct(mask):
    out = 0
    for sgn, t in [(1, 'Frank'), (-1, 'Zhao')]:
        a, b = W[t][0] * mask, W[t][1] * mask
        out = out + sgn * np.log2((a / a.sum()) @ n / ((b / b.sum()) @ n))
    return out
def eff(y, stage):
    d = libs.assign(y=y, mut=(libs['gt'] == 'mut').astype(float)); d = d[d.stage == stage]
    return smf.ols('y ~ mut + C(collection)', d).fit().params['mut']
print('weighted sites in Cre regions (+/-10 kb):', int(inbl.sum()),
      'Frank weight share high/low', [round(float(W['Frank'][k][inbl].sum()), 4) for k in (0, 1)],
      'Zhao', [round(float(W['Zhao'][k][inbl].sum()), 4) for k in (0, 1)])
for lab, m in [('all', np.ones(len(c))), ('no Cre regions', (~inbl).astype(float)), ('no chr6', (c.chrom != 'chr6').to_numpy().astype(float)),
               ('no chr8', (c.chrom != 'chr8').to_numpy().astype(float))]:
    y = direct(m); print(lab, 'P12 %.3f adult %.3f' % (eff(y, 'P12'), eff(y, 'adult')))
# chr6 sites: where is their contribution concentrated?
six = (c.chrom == 'chr6').to_numpy()
print('chr6 sites with weight:', int(six.sum()))
