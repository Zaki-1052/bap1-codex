# research/reviews/opus_audit/gst_runs/code/gene_lists.py
"""Write the two gene lists used to restrict the Feb universe to Aug-tested genes.
  aug_gst_symbols.txt   unique SYMBOLs assigned to any Aug region (handoff H4)
  aug_local_genes.txt   genes with >= 1 local clean Aug peak (local_gst.py aug output)
Run after annotate_aug.R (first list) and after `local_gst.py aug` (second list).
Usage: python gene_lists.py symbols|local"""
import sys
from pathlib import Path
import pandas as pd
S = Path('/data2/codex/work/scratch/opus_audit/gst_runs')
if sys.argv[1] == 'symbols':
    a = pd.read_csv(S / 'aug_annotated.tsv.gz', sep='\t', low_memory=False)
    assert a.FDR.is_monotonic_increasing
    syms = sorted(a.SYMBOL.dropna().unique())
    (S / 'aug_gst_symbols.txt').write_text('\n'.join(syms) + '\n'); print('symbols', len(syms))
else:
    g = pd.read_csv(S / 'local_genes_aug.tsv.gz', sep='\t')
    (S / 'aug_local_genes.txt').write_text('\n'.join(g.gene) + '\n'); print('local genes', len(g))
