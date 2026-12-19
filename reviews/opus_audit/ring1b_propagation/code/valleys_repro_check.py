# research/reviews/opus_audit/ring1b_propagation/code/valleys_repro_check.py
"""Reproduce valleys/fate.py's 'R_gain x early_only' held-out core total interaction (cut 30, panel ring) from
work/retained/ring_dna/properties.parquet and valleys/results/fate_assignments.parquet, as a check before
re-averaging subsets (peaks_pairs.py valleys_sets). interaction = core_adult_total_B{3-late}_d - core_P12_total_B{3-early}_d
(strata.split_values)."""
import datetime
import pandas as pd
print(datetime.datetime.now(datetime.UTC).isoformat(), "UTC")
pr = pd.read_parquet('/data2/codex/work/retained/ring_dna/properties.parquet')
fa = pd.read_parquet('/data2/codex/research/investigations/valleys/results/fate_assignments.parquet')
r = pr[pr.panel == 'ring']
res = []
for e in [1, 2]:
    for l in [1, 2]:
        st = fa[(fa.panel == 'ring') & (fa.cut == 30) & (fa.early == e) & (fa.late == l)][['row', 'state']]
        z = r.merge(st, on='row', validate='1:1')
        z['inter'] = z[f'core_adult_total_B{3-l}_d'] - z[f'core_P12_total_B{3-e}_d']
        g = z.ring_direction.eq('gain'); eo = z.state.isin(['retained_part', 'no_remnant'])
        res.append((e, l, int(g.sum()), int((g & eo).sum()), z.inter[g & eo].mean()))
d = pd.DataFrame(res, columns=['early', 'late', 'n_R_gain', 'n_early_only', 'interaction'])
print(d.round(3).to_string(index=False)); print('mean interaction', round(d.interaction.mean(), 3))
w = pd.read_csv('/data2/codex/research/investigations/valleys/results/fate.tsv.gz', sep='\t')
q = w[(w.cut == 30) & (w.panel == 'ring') & (w.group == 'R_gain') & (w.state == 'early_only') & (w.category == 'absolute') & (w.measure == 'core_total_interaction')]
print(q[['measure', 'n_min', 'n_max', 'value', 'lo', 'hi']].to_string(index=False))
