# research/investigations/ub_composition/lab_trace/code/density_match_A.py
"""Robustness of density_match.py: density from the average of control and mutant means (A of an
MA plot) instead of the control mean, which avoids selecting on the control value alone, and the
me3 minus quiet difference within each collection date (ratio of sums within date, deciles
4-8 pooled, where both sets have >=100 regions on the depth scale)."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

LIBS = [f"Ctrl{i}" for i in range(1, 7)] + [f"Mut{i}" for i in range(1, 7)]
DATES = {"2023-09-27": (["Ctrl1"], ["Mut1"]), "2024-01-03": (["Ctrl2"], ["Mut2"]),
         "2024-07-25": (["Ctrl3", "Ctrl4"], ["Mut3", "Mut4"]), "2025-05-14": (["Ctrl5", "Ctrl6"], ["Mut5", "Mut6"])}
res = Path(sys.argv[1])
rows, drows = [], []
for me3 in ["me3late", "me3ctrl"]:
    for sc in ["rnorm", "depth_q30u"]:
        parts = []
        for s in [me3, "quietwin"]:
            d = pd.read_csv(res / f"region_matrix_{s}_{sc}.tsv.gz", sep="\t")
            nb = np.ceil(d.end / 50) - np.floor(d.start / 50)
            c, m = d[LIBS[:6]].mean(axis=1), d[LIBS[6:]].mean(axis=1)
            ok = (c > 0) & (m > 0)
            p = d.loc[ok, LIBS].copy()
            p["set"] = "me3" if s != "quietwin" else "quiet"
            p["c"], p["m"], p["dens"] = c[ok], m[ok], ((c + m) / 2 / nb)[ok]
            parts.append(p)
        p = pd.concat(parts, ignore_index=True)
        p["dec"] = pd.qcut(p.dens, 10, labels=False) + 1
        for i, g in p.groupby("dec"):
            r = {"me3_set": me3, "scale": sc, "A_density_decile": i}
            for k, gg in g.groupby("set"):
                r[f"n_{k}"] = len(gg)
                r[f"median_lfc_{k}"] = np.log2(gg.m / gg.c).median()
                r[f"ros_{k}"] = np.log2(gg.m.sum() / gg.c.sum())
            rows.append(r)
        # per-date contrast in the overlapping deciles
        cnt = p.groupby(["dec", "set"]).size().unstack(fill_value=0)
        both = cnt.index[(cnt.get("me3", 0) >= 100) & (cnt.get("quiet", 0) >= 100)]
        sub = p[p.dec.isin(both)]
        for dt, (ct, mu) in DATES.items():
            vals = {}
            for k, gg in sub.groupby("set"):
                # within-decile ratio of sums, averaged over deciles with equal weight
                per = [np.log2(g2[mu].mean(axis=1).sum() / g2[ct].mean(axis=1).sum()) for _, g2 in gg.groupby("dec")]
                vals[k] = np.mean(per)
            drows.append({"me3_set": me3, "scale": sc, "date": dt, "deciles": ",".join(map(str, both)),
                          "ros_me3": vals["me3"], "ros_quiet": vals["quiet"], "diff_me3_minus_quiet": vals["me3"] - vals["quiet"]})
out = pd.DataFrame(rows)
out["median_diff"] = out.median_lfc_me3 - out.median_lfc_quiet
out["ros_diff"] = out.ros_me3 - out.ros_quiet
out.to_csv(res / "density_match_A.tsv", sep="\t", index=False)
dd = pd.DataFrame(drows)
dd.to_csv(res / "density_match_A_dates.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(out.round(3).to_string(index=False))
print(dd.round(3).to_string(index=False))
