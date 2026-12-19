# research/reviews/opus_audit/astra_timing/verify/code/vcap.py
"""Feasibility cap for a uniform background: density of each Frank territory (Early/Late x core/far flank)
relative to the readable-uniform expectation N*1001/G, per library; kappa difference at the cap."""
import numpy as np, pandas as pd
from pathlib import Path
from scipy import stats
R = Path('/data2/codex/research'); V = R / 'reviews/opus_audit/astra_timing/verify/results'
libs = pd.read_csv(V / 'libraries.tsv', sep='\t'); S = libs['sample'].tolist()
c = pd.read_parquet(V / 'counts.parquet'); c = c[c.panel == 'frank']
seq = pd.read_csv(R / 'investigations/masking/results/sequence.tsv', sep='\t'); seq = seq[seq.chrom.isin([f'chr{i}' for i in range(1, 20)])]
G = float((seq.length - seq.N_historical).sum())
unif = libs.total_unique.to_numpy(float) * 1001 / G
late = (c.label == 'Late').to_numpy()
core = c[[f'{s}|core' for s in S]].to_numpy(float); far = c[[f'{s}|far' for s in S]].to_numpy(float) * 1001 / 16000
d = pd.DataFrame(dict(sample=S, stage=libs.stage, gt=libs['gt'],
                      core_early=core[~late].mean(0) / unif, core_late=core[late].mean(0) / unif,
                      far_early=far[~late].mean(0) / unif, far_late=far[late].mean(0) / unif))
d.to_csv(V / 'territory_density.tsv', sep='\t', index=False, float_format='%.4g')
pd.set_option('display.width', 200)
print(d.round(3).to_string(index=False))
cap = d[['core_early', 'core_late', 'far_early', 'far_late']].min(axis=1)
print('per-library cap (min density / uniform):', dict(zip(S, cap.round(3))))
lam = cap.min(); print('overall uniform-background cap lambda =', round(lam, 3), 'set by', S[int(cap.argmin())],
      d.loc[cap.argmin(), ['core_early', 'core_late', 'far_early', 'far_late']].astype(float).idxmin())
sw = pd.read_csv(V / 'kappa_background_sweep.tsv', sep='\t'); sw = sw[sw.valid]
row = sw.iloc[(sw.lam - lam).abs().argmin()] if (sw.lam <= lam).any() else None
print('sweep row nearest the cap (at or below):'); print(sw[sw.lam <= lam].tail(1).round(3).to_string(index=False))
