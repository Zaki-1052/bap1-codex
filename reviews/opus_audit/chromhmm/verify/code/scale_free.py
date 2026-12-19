# research/reviews/opus_audit/chromhmm/verify/code/scale_free.py
"""Scale-free contrasts from the raw fragment counts (fragment_counts.tsv): a per-library constant cancels when
state 3 is compared with another class in the same library, so these hold under any common closure
(depth, percentile, spike-in, per nucleus). log2 mut/ctrl of the ratio of class counts, pooled and per date."""
import sys

import numpy as np
import pandas as pd

D = pd.read_csv(sys.argv[1], sep="\t")
rows = []
for a, b in [("S3", "S2"), ("S3", "S12"), ("S3", "S14"), ("S2", "S12")]:
    for reg in ["seg", "win"]:
        r = D[f"{a}_{reg}"] / D[f"{b}_{reg}"]
        d = D.assign(r=r)
        eff = lambda x: np.log2(x[x.genotype == "mut"].r.mean() / x[x.genotype == "ctrl"].r.mean())
        dated = {k: eff(g) for k, g in d.groupby("date")}
        rows.append(dict(contrast=f"{a}/{b}", region=reg, pooled_6v6=eff(d),
                         dates_negative=sum(v < 0 for v in dated.values()),
                         dated=";".join(f"{k}:{v:+.4f}" for k, v in sorted(dated.items()))))
R = pd.DataFrame(rows)
R.to_csv(sys.argv[2], sep="\t", index=False, float_format="%.4f")
print(R.to_string(index=False))
