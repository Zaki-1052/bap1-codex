# research/reviews/opus_audit/gst_runs/verify/code/v_g2_bh.py
"""G2 sub-claim: re-applying BH to the Feb p-values of only the Feb windows overlapping Aug regions
raises the number of Aug calls with a same-sign Feb call (auditor: up 4,802 -> 5,402; down 726 -> 1,074)."""
import numpy as np, pandas as pd, bioframe as bf
from statsmodels.stats.multitest import multipletests
AUTO = [f'chr{i}' for i in range(1, 20)]
f = pd.read_csv('/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt', sep='\t', usecols=['seqnames','start','end','Fold','p.value','FDR']).rename(columns={'seqnames':'chrom'})
a = pd.read_csv('/data2/rs_256/workdir/DPA/MeCP2/260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final_diffbind_results.txt', sep='\t', usecols=['seqnames','start','end','Fold','FDR']).rename(columns={'seqnames':'chrom'})
f = f[f.chrom.isin(AUTO)].reset_index(drop=True); a = a[a.chrom.isin(AUTO)].reset_index(drop=True)
ov = bf.overlap(a, f, how='inner', return_index=True, suffixes=('', '_f'))
inside = np.zeros(len(f), bool); inside[ov.index_f.unique().astype(int)] = True
f['fdr_in'] = np.nan
f.loc[inside, 'fdr_in'] = multipletests(f.loc[inside, 'p.value'], method='fdr_bh')[1]
ov = ov.merge(f[['fdr_in']], left_on='index_f', right_index=True)
for col, lab in [('FDR_f', 'original Feb FDR'), ('fdr_in', 'BH within Aug regions')]:
    ov['fc'] = np.where(ov[col] < .05, np.sign(ov.Fold_f), 0)
    g = ov.groupby('index')
    up = g.fc.apply(lambda s: (s == 1).any()); dn = g.fc.apply(lambda s: (s == -1).any())
    ac = np.where(a.FDR < .05, np.sign(a.Fold), 0)
    idx = up.index.values
    print(f'{lab}: Aug-up regions with Feb up call {int((ac[idx] == 1)[up.values].sum())} of {int((ac[idx]==1).sum())}; '
          f'Aug-down with Feb down call {int((ac[idx] == -1)[dn.values].sum())} of {int((ac[idx]==-1).sum())}; Feb windows inside {int(inside.sum())}')
