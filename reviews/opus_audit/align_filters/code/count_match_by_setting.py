# research/reviews/opus_audit/align_filters/code/count_match_by_setting.py
"""Which emulated read-filter setting best reproduces a lab DiffBind run's normalized counts?
For each library and setting: fraction of sites whose lab/emulated ratio lies within 0.5% of the
library's median ratio (1.0 = exact up to the size factor).
Usage: python count_match_by_setting.py PREFIX LAB_NORMCOUNTS LIBTABLE OUT_TSV"""
import sys
import numpy as np
import pandas as pd
prefix, normf, libtable, out = sys.argv[1:5]
nc = pd.read_csv(normf)
libs = pd.read_csv(libtable, sep="\t")
rows = []
for s in ["Q0", "Q10", "Q15", "Q30", "Q0D", "Q15D"]:
    q = pd.read_csv(f"{prefix}_counts_{s}.tsv.gz", sep="\t").set_index("site").reindex(np.arange(len(nc)))
    for col in libs.column:
        mine = q[col].to_numpy(float); lab = nc[col].to_numpy(float)
        ok = mine > 0
        r = lab[ok] / mine[ok]; med = np.median(r)
        rows.append({"setting": s, "column": col, "frac_within_0.5pct": np.mean(np.abs(r / med - 1) < 0.005),
                     "lab_lt_mine": np.mean(lab[ok] / med < mine[ok] - 0.5), "lab_gt_mine": np.mean(lab[ok] / med > mine[ok] + 0.5)})
d = pd.DataFrame(rows)
d.round(4).to_csv(out, sep="\t", index=False)
print(d.groupby("setting")[["frac_within_0.5pct", "lab_lt_mine", "lab_gt_mine"]].mean().round(3).to_string())
