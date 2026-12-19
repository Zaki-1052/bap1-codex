# research/reviews/opus_audit/chromhmm/code/subset_4v4.py
"""Sensitivity: the 'addison_' H2AK119ub state matrices use libraries Ctrl1-4/Mut1-4 only (8 labels in the
deepTools header), the 'Bullarda__' matrices use all 6 v 6. Recompute the in-state genotype effects for
Ctrl1-4 v Mut1-4 from the per-library sums written by state_genotype_scale.py."""
import sys

import numpy as np
import pandas as pd

d = sys.argv[1] if len(sys.argv) > 1 else "results"
D = pd.read_csv(f"{d}/state_genotype_library_sums.tsv", sep="\t")
D = D[(D.mark == "H2AK119ub") & D.track.str.match(r"H2AK119ub(Ctrl|Mut)[1-4]\.bw")]
rows = []
for s, g in D.groupby("state"):
    for region, col in [("segments", "seg_sum"), ("deeptools_windows", "win_sum")]:
        g = g.assign(share=g[col] / g.readable_total)
        c, m = g[g.genotype == "ctrl"], g[g.genotype == "mut"]
        dd = []
        for _, gd in g.groupby("date"):
            cd, md = gd[gd.genotype == "ctrl"], gd[gd.genotype == "mut"]
            dd.append(np.log2(md.share.mean() / cd.share.mean()))
        rows.append(dict(mark="H2AK119ub", libraries="Ctrl1-4 v Mut1-4", state=s, region=region, n_ctrl=len(c), n_mut=len(m),
                         lab_pooled=np.log2(m[col].mean() / c[col].mean()), depth_pooled=np.log2(m.share.mean() / c.share.mean()),
                         depth_dated=np.mean(dd), depth_dates_negative=int(np.sum(np.array(dd) < 0)), n_dates=len(dd)))
R = pd.DataFrame(rows)
R.to_csv(f"{d}/state_genotype_scale_ub_4v4.tsv", sep="\t", index=False, float_format="%.4f")
print(R.to_string())
