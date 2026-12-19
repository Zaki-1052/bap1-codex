# research/investigations/ub_composition/lab_trace/code/tail_check.py
"""Why per-region median log2FC and ratio of sums differ (quiet windows vs H3K27me3 regions).
For each set and scale: share of summed control signal in the top 1% / 5% of regions (ranked by
control mean), median log2(mean mut / mean ctrl) by decile of control mean, and ratio of sums
after removing the top 1% / 5% of regions by control mean or by mutant+control mean."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

LIBS = [f"Ctrl{i}" for i in range(1, 7)] + [f"Mut{i}" for i in range(1, 7)]
res = Path(sys.argv[1])
rows, dec = [], []
for s in ["me3late", "me3ctrl", "quietwin", "pcgenes"]:
    for sc in ["rnorm", "depth_q30u"]:
        d = pd.read_csv(res / f"region_matrix_{s}_{sc}.tsv.gz", sep="\t")
        c, m = d[LIBS[:6]].mean(axis=1), d[LIBS[6:]].mean(axis=1)
        ok = (c > 0) & (m > 0)
        c, m = c[ok], m[ok]
        lfc = np.log2(m / c)
        order = c.sort_values(ascending=False).index
        tot = c.sum()
        r = {"set": s, "scale": sc, "n": len(c), "median_lfc": lfc.median(),
             "ratio_of_sums": np.log2(m.sum() / c.sum()),
             "ctrl_share_top1pct": c[order[: len(c) // 100]].sum() / tot,
             "ctrl_share_top5pct": c[order[: len(c) // 20]].sum() / tot}
        for k, lab in [(100, "1pct"), (20, "5pct")]:
            keep = order[len(c) // k:]
            r[f"ratio_of_sums_drop_top{lab}_by_ctrl"] = np.log2(m[keep].sum() / c[keep].sum())
            both = (c + m).sort_values(ascending=False).index[len(c) // k:]
            r[f"ratio_of_sums_drop_top{lab}_by_both"] = np.log2(m[both].sum() / c[both].sum())
        # ratio of sums vs median of per-region log ratios after trimming top 5% by both
        rows.append(r)
        q = pd.qcut(c.rank(method="first"), 10, labels=False)
        for i in range(10):
            sel = q == i
            dec.append({"set": s, "scale": sc, "ctrl_decile": i + 1, "n": int(sel.sum()),
                        "ctrl_mean_median": c[sel].median(), "median_lfc": lfc[sel].median(),
                        "ratio_of_sums": np.log2(m[sel].sum() / c[sel].sum())})
out = pd.DataFrame(rows)
out.to_csv(res / "tail_check.tsv", sep="\t", index=False)
dd = pd.DataFrame(dec)
dd.to_csv(res / "tail_check_deciles.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(out.round(3).to_string(index=False))
print(dd.pivot_table(index=["set", "scale"], columns="ctrl_decile", values="median_lfc").round(3).to_string())
print(dd.pivot_table(index=["set", "scale"], columns="ctrl_decile", values="ratio_of_sums").round(3).to_string())
