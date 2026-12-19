# research/investigations/ub_composition/lab_trace/code/density_readable.py
"""Check that the density comparison is not driven by hard-masked (unreadable) bins:
density per readable bin (label != unreadable), A-based (mean of ctrl and mut means), depth_q30u
scale; restricts both sets to regions with >=80% readable bins; pooled deciles; ratio of sums."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

LIBS = [f"Ctrl{i}" for i in range(1, 7)] + [f"Mut{i}" for i in range(1, 7)]
res = Path(sys.argv[1])
z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
cum = {}
for i in range(1, 20):
    lab = z[f"lab_chr{i}"]
    cum[f"chr{i}"] = np.concatenate([[0], np.cumsum(lab != 7)])
rows = []
for me3 in ["me3late"]:
    for sc in ["depth_q30u", "rnorm"]:
        parts = []
        for s in [me3, "quietwin"]:
            d = pd.read_csv(res / f"region_matrix_{s}_{sc}.tsv.gz", sep="\t")
            b0 = (d.start // 50).astype(int).to_numpy()
            b1 = ((d.end - 1) // 50 + 1).astype(int).to_numpy()
            rd = np.array([cum[ch][min(e, cum[ch].size - 1)] - cum[ch][s0] for ch, s0, e in zip(d.chrom, b0, b1)])
            frac = rd / (b1 - b0)
            c, m = d[LIBS[:6]].mean(axis=1), d[LIBS[6:]].mean(axis=1)
            ok = (c > 0) & (m > 0) & (frac >= 0.8)
            parts.append(pd.DataFrame({"set": "quiet" if s == "quietwin" else "me3", "c": c[ok], "m": m[ok],
                                       "dens": ((c + m) / 2 / np.maximum(rd, 1))[ok], "frac": frac[ok]}))
        p = pd.concat(parts, ignore_index=True)
        p["dec"] = pd.qcut(p.dens, 10, labels=False) + 1
        for i, g in p.groupby("dec"):
            r = {"scale": sc, "A_density_per_readable_bin_decile": i}
            for k, gg in g.groupby("set"):
                r[f"n_{k}"] = len(gg)
                r[f"ros_{k}"] = np.log2(gg.m.sum() / gg.c.sum())
            rows.append(r)
        print(sc, "regions kept:", p.groupby("set").size().to_dict(), "mean readable frac:", p.groupby("set").frac.mean().round(3).to_dict())
out = pd.DataFrame(rows)
out["ros_diff_me3_minus_quiet"] = out.get("ros_me3") - out.get("ros_quiet")
out.to_csv(res / "density_readable.tsv", sep="\t", index=False)
print(out.round(3).to_string(index=False))
