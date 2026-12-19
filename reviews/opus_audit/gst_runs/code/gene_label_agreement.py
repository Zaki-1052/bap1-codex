# research/reviews/opus_audit/gst_runs/code/gene_label_agreement.py
"""Gene-level agreement of the local GST-gain label between the Feb and Aug
runs, on genes eligible under both (local clean peak in both runs).
Output: results/local_gain_label_crosstab.tsv"""
from pathlib import Path
import pandas as pd
S = Path('/data2/codex/work/scratch/opus_audit/gst_runs'); OUT = Path(__file__).resolve().parents[1] / 'results'
f = pd.read_csv(S / 'local_genes_feb_lab.tsv.gz', sep='\t'); a = pd.read_csv(S / 'local_genes_aug.tsv.gz', sep='\t')
m = f.merge(a, on='gene', suffixes=('_feb', '_aug'), how='outer', indicator=True)
print('genes local in Feb only / Aug only / both:', m._merge.value_counts().to_dict())
b = m[m._merge == 'both']
x = pd.crosstab(b.gain_local_feb.rename('Feb local gain'), b.gain_local_aug.rename('Aug local gain'))
print(x)
r = x.stack().rename('n').reset_index(); r.to_csv(OUT / 'local_gain_label_crosstab.tsv', sep='\t', index=False)
only_f = m[(m._merge == 'left_only')]
print('Feb-only local genes:', len(only_f), 'of which Feb gain', int(only_f.gain_local_feb.sum()), 'joint DNA call', int(only_f.new_joint_feb.sum()))
g = only_f[only_f.gain_local_feb == True]
print('  Feb-only gain genes with joint DNA call', int(g.new_joint_feb.sum()), 'of', len(g))
