# research/reviews/opus_audit/astra_timing/verify/code/vloo.py
"""Leave-one-library-out ranges for the Frank interaction and the adult history contrast (collection-adjusted OLS
per age, Welch-Satterthwaite interaction), from the verifier's per-library values."""
import numpy as np, pandas as pd, statsmodels.formula.api as smf
from scipy import stats
from pathlib import Path
R = Path('/data2/codex/research'); V = R / 'reviews/opus_audit/astra_timing/verify/results'
libs = pd.read_csv(V / 'libraries.tsv', sep='\t'); S = libs['sample'].tolist()
fv = pd.read_csv(V / 'frank_library_values.tsv', sep='\t').set_index('sample').loc[S]
c = pd.read_parquet(V / 'counts.parquet'); hc = c[c.panel == 'history'].reset_index(drop=True)
h = pd.read_parquet(R / 'investigations/nuclear/results/history_weights.parquet'); h = h[h.model == 'all_measured']
n = hc[[f'{s}|core' for s in S]].to_numpy(float); y_h = 0
for sgn, t in [(1, 'Frank'), (-1, 'Zhao')]:
    j = hc[['chrom', 'center']].merge(h[h.target == t], how='left', on=['chrom', 'center']).fillna(0)
    y_h = y_h + sgn * np.log2((j.w_high.to_numpy() @ n) / (j.w_low.to_numpy() @ n))
def fit(y, d, stage):
    d = d.assign(y=y, mut=(d['gt'] == 'mut').astype(float)); d = d[d.stage == stage]
    f = smf.ols('y ~ mut + C(collection)', d).fit(); return f.params['mut'], f.bse['mut'], f.df_resid
rows = []
for name, y in [('frank_RoM', fv.frag_RoM.to_numpy()), ('history_direct_RoM', y_h)]:
    for j, s in enumerate(S):
        k = np.ones(len(S), bool); k[j] = False
        d = libs[k].reset_index(drop=True); yy = y[k]
        p, a = fit(yy, d, 'P12'), fit(yy, d, 'adult')
        v1, v2 = p[1] ** 2, a[1] ** 2; df = (v1 + v2) ** 2 / (v1 ** 2 / p[2] + v2 ** 2 / a[2]); se = np.sqrt(v1 + v2)
        it = a[0] - p[0]; hh = stats.t.ppf(.975, df) * se
        ha = stats.t.ppf(.975, a[2]) * a[1]
        rows.append(dict(series=name, dropped=s, P12=p[0], adult=a[0], adult_lo=a[0] - ha, adult_hi=a[0] + ha, interaction=it, int_lo=it - hh, int_hi=it + hh))
r = pd.DataFrame(rows); r.to_csv(V / 'loo.tsv', sep='\t', index=False, float_format='%.5g')
print(r.groupby('series')[['P12', 'adult', 'interaction', 'int_hi', 'adult_hi']].agg(['min', 'max']).round(3).T.to_string())
