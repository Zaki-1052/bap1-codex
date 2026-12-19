# research/reviews/opus_audit/astra_trans/code/compare_astra.py
"""Compare the audit's frozen per-library quantities and contrasts (results/) with
Astra's lab100_enrichment.tsv.gz and lab100_effects.tsv.gz. Run after logs/freeze.log."""
import numpy as np, pandas as pd
A = '/data2/codex/research/investigations/nuclear/results/'
a = pd.read_csv(A + 'lab100_enrichment.tsv.gz', sep='\t')
m = pd.read_csv('results/library_quantities.tsv', sep='\t')
print('Astra sources/targets:', sorted(a.source.unique()), sorted(a.target.unique()), 'scales', a.scale.unique())
rows = []
for scale, kind in [('raw', 'raw'), ('balanced', 'bal')]:
    for (src, tgt, panel) in [('enh', 'enh', 'enhxenh'), ('gene', 'gene', 'genexgene'), ('lab', 'lab', 'labxlab'), ('enh', 'gene', 'enhxgene')]:
        x = a.query('scale==@scale and source==@src and target==@tgt')
        y = m.query("mask=='merged' and kind==@kind and panel==@panel")
        if x.empty or y.empty:
            print('missing', scale, src, tgt, len(x), len(y)); continue
        j = x.merge(y, left_on=['sample', 'omit'], right_on=['library', 'omit'], suffixes=('_astra', '_audit'))
        for q in ['preference', 'uniform', 'supply']:
            r = (j[f'{q}_astra'] / j[f'{q}_audit'] - 1).abs()
            rows.append(dict(scale=scale, panel=panel, quantity=q, n=len(j), max_rel_diff=r.max()))
        if scale == 'raw':
            for qa, qm in [('obs', 'O'), ('unif_exp', 'U'), ('cond_exp', 'M')]:
                r = (j[qa] / j[qm] - 1).abs()
                rows.append(dict(scale=scale, panel=panel, quantity=f'{qa} vs {qm}', n=len(j), max_rel_diff=r.max()))
R = pd.DataFrame(rows); print(R.to_string(index=False))
R.to_csv('results/compare_astra_libraries.tsv', sep='\t', index=False)
e = pd.read_csv(A + 'lab100_effects.tsv.gz', sep='\t')
print(e.metric.unique(), e.contrast.unique()[:30], e.test.unique())
