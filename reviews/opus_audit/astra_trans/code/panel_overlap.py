# research/reviews/opus_audit/astra_trans/code/panel_overlap.py
"""Usable-bin overlap between the enhancer-dense, gene-dense and lab-domain panels on the primary mask."""
import numpy as np
d = np.load('results/design.npz'); v = d['mask__merged']; e = d['panel__enh']; g = d['panel__gene']; l = d['panel__lab']
print('usable bins enh', int(((e > 0) & v).sum()), 'gene', int(((g > 0) & v).sum()), 'lab', int(((l > 0) & v).sum()))
print('usable bins shared enh&gene', int(((e > 0) & (g > 0) & v).sum()), 'enh&lab', int(((e > 0) & (l > 0) & v).sum()))
print('chromosomes with usable enh bins', len(set(d['chrom'][(e > 0) & v])), 'gene', len(set(d['chrom'][(g > 0) & v])))
