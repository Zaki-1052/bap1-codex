# research/reviews/opus_audit/gst_runs/code/aug_count_floor.py
"""Does the Aug region set look like a count-threshold filter? Report the
distribution of per-region max and mean normalized counts (DiffBind filter
statistics) in the Aug normalized-count table. stdout only."""
import pandas as pd, numpy as np
n = pd.read_csv('/data2/rs_256/workdir/DPA/MeCP2/260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final_normalized_counts.csv')
s = [c for c in n.columns if 'ctrl' in c or 'mut' in c]
for name, v in [('max', n[s].max(1)), ('mean', n[s].mean(1)), ('sum', n[s].sum(1)), ('min', n[s].min(1))]:
    print(name, 'quantiles', np.round(v.quantile([0, .001, .01, .05, .5]).values, 2).tolist())
w = n.end - n.start + 1
print('width quantiles', w.quantile([0, .01, .05, .5]).tolist())
print('density (mean count per kb) quantiles', np.round((n[s].mean(1) / w * 1000).quantile([0, .001, .01, .05, .5]).values, 2).tolist())
