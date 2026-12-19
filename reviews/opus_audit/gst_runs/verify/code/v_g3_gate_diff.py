# research/reviews/opus_audit/gst_runs/verify/code/v_g3_gate_diff.py
"""Name the gene(s) behind the one-gene gate difference (my Feb local universe 14,562 vs Astra's gst_genes 14,563)."""
import numpy as np, pandas as pd, bioframe as bf
R = '/data2/codex/research/reviews/final'
M = '/data2/codex/repos/mariner_hi-c'
AUTO = [f'chr{i}' for i in range(1, 20)]
g = pd.read_csv(f'{R}/coordinates/gst_genes.tsv.gz', sep='\t')
a = pd.read_csv(f'{R}/eligibility_analyzed.tsv.gz', sep='\t', usecols=['gene', 'chrom', 'start', 'end'])
b = pd.read_csv(f'{R}/coordinates/gene_equivalence.tsv.gz', sep='\t').rename(columns={'name': 'gene'})
z = a.merge(b[['gene', 'chrom', 'start', 'end', 'exclusive_end', 'new_joint']], on=['gene', 'chrom', 'start', 'end'])
z['end'] = z.exclusive_end; z = z[z.chrom.isin(AUTO)]
p = pd.read_csv(f'{M}/peaks/mecp2/MeCP2_annotated.txt', sep='\t', usecols=['seqnames', 'start', 'end', 'Fold', 'FDR', 'SYMBOL']).rename(columns={'seqnames': 'chrom'})
p = p[p.chrom.isin(AUTO)]
ov = bf.overlap(z[['chrom', 'start', 'end', 'gene']], p, how='inner', suffixes=('', '_p'))
mine = set(ov[ov.SYMBOL_p == ov.gene].gene)
astra = set(g.gene)
print('Astra-only genes:', sorted(astra - mine)); print('mine-only genes:', sorted(mine - astra))
for gene in sorted(astra ^ mine):
    zz = z[z.gene == gene]; print(zz.to_string(index=False))
    pp = p[(p.SYMBOL == gene)]; print(pp.to_string(index=False)[:2000])
    print(g[g.gene == gene].to_string(index=False))
