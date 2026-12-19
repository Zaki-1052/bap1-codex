# research/reviews/opus_audit/gst_runs/code/feb_bh_in_aug.py
"""Is the gain of Aug-only calls a multiple-testing effect? Re-apply BH to the
Feb p-values of only those Feb windows that overlap an Aug region (autosomes),
and count calls inside Aug-called and Aug-not-called regions. stdout and
results/feb_bh_in_aug.tsv"""
from pathlib import Path
import numpy as np, pandas as pd, bioframe as bf
from scipy.stats import false_discovery_control
OUT = Path(__file__).resolve().parents[1] / 'results'
AUTO = [f'chr{i}' for i in range(1, 20)]
f = pd.read_csv('/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt', sep='\t', usecols=['seqnames','start','end','Fold','p.value','FDR']).rename(columns={'seqnames':'chrom','p.value':'p'})
a = pd.read_csv('/data2/rs_256/workdir/DPA/MeCP2/260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final_diffbind_results.txt', sep='\t').rename(columns={'seqnames':'chrom'})
f = f[f.chrom.isin(AUTO)].copy(); a = a[a.chrom.isin(AUTO)].copy(); f['start'] -= 1; a['start'] -= 1
a['aug_call'] = np.where(a.FDR < .05, np.sign(a.Fold), 0); a['aug_id'] = np.arange(len(a))
ov = bf.overlap(f.assign(fid=np.arange(len(f))), a[['chrom','start','end','aug_id','aug_call']], how='inner', suffixes=('', '_a'))
ov = ov.drop_duplicates('fid')
ov['q_within'] = false_discovery_control(ov.p.values, method='bh')
rows = []
for state, g in ov.groupby('aug_call_a'):
    per_region = g.groupby('aug_id_a').agg(orig=('FDR', lambda x: (x < .05).any()), within=('q_within', lambda x: (x < .05).any()))
    rows.append(dict(aug_region_state={-1: 'Aug down', 0: 'Aug not called', 1: 'Aug up'}[state], n_regions=len(per_region),
                     with_feb_call_original_BH=int(per_region.orig.sum()), with_feb_call_BH_within_Aug_windows=int(per_region.within.sum())))
r = pd.DataFrame(rows); print('Feb windows overlapping Aug regions:', len(ov)); print(r.to_string(index=False))
r.to_csv(OUT / 'feb_bh_in_aug.tsv', sep='\t', index=False)
