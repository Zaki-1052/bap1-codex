# research/investigations/ub_composition/lab_trace/code/density_match.py
"""Compare H3K27me3 regions with quiet windows at matched control signal density.
Density = control mean signal / number of 50 bp bins in the region. Pooled deciles of density
over the two sets; within each decile, per-region median log2(mean mut / mean ctrl) and ratio
of sums for each set, and the me3 minus quiet difference."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

LIBS = [f"Ctrl{i}" for i in range(1, 7)] + [f"Mut{i}" for i in range(1, 7)]
res = Path(sys.argv[1])
rows = []
for me3 in ["me3late", "me3ctrl"]:
    for sc in ["rnorm", "depth_q30u"]:
        parts = []
        for s in [me3, "quietwin"]:
            d = pd.read_csv(res / f"region_matrix_{s}_{sc}.tsv.gz", sep="\t")
            nb = np.ceil(d.end / 50) - np.floor(d.start / 50)
            c, m = d[LIBS[:6]].mean(axis=1), d[LIBS[6:]].mean(axis=1)
            ok = (c > 0) & (m > 0)
            parts.append(pd.DataFrame({"set": s, "c": c[ok], "m": m[ok], "dens": (c / nb)[ok]}))
        p = pd.concat(parts, ignore_index=True)
        p["dec"] = pd.qcut(p.dens, 10, labels=False)
        for i, g in p.groupby("dec"):
            r = {"me3_set": me3, "scale": sc, "density_decile": i + 1, "density_median": g.dens.median()}
            for s, gg in g.groupby("set"):
                k = "me3" if s != "quietwin" else "quiet"
                r[f"n_{k}"] = len(gg)
                r[f"median_lfc_{k}"] = np.log2(gg.m / gg.c).median()
                r[f"ros_{k}"] = np.log2(gg.m.sum() / gg.c.sum())
            rows.append(r)
out = pd.DataFrame(rows)
out["median_diff_me3_minus_quiet"] = out.median_lfc_me3 - out.median_lfc_quiet
out["ros_diff_me3_minus_quiet"] = out.ros_me3 - out.ros_quiet
out.to_csv(res / "density_match.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(out.round(3).to_string(index=False))
