# research/reviews/opus_audit/code_main/code/compartment_matched_audit.py (audit copy: input folder from argv[1]; output written there)
"""Domain-minus-quiet (and active-minus-quiet) contrasts within cells of the same control PC1 quintile
and distance-to-H3K27ac stratum, per unit, then averaged over cells weighted by the territory of the
focal class in each cell. Removes the confounding of compartment and distance.
"""
import glob
import numpy as np
import pandas as pd
import sys
D = sys.argv[1].rstrip("/") + "/"
C = pd.concat([pd.read_csv(f, sep="\t", dtype={"unit": str}) for f in sorted(glob.glob(D + "counts_*.tsv.gz"))])
C = C[(C.cls != "unreadable") & (C.pc_ref == "adultPC1") & (C.pcq >= 0)]
T = pd.read_csv(D + "territory_bins.tsv", sep="\t")
tot = C.groupby("name").n.sum()
C["cls2"] = C.cls.replace({"quiet_inter": "quiet", "quiet_genic": "quiet"})
g = C.groupby(["name", "mark", "age", "unit", "genotype", "cls2", "pcq", "dist"]).n.sum().reset_index()
g["l"] = np.log2((g.n + 0.5) / g.name.map(tot))
m = g.groupby(["mark", "age", "unit", "genotype", "cls2", "pcq", "dist"]).l.mean().unstack("genotype").dropna()
m["eff"] = m.mut - m.ctrl
e = m.eff.unstack("cls2")
T["cls2"] = T.cls.replace({"quiet_inter": "quiet", "quiet_genic": "quiet"})
TT = T.groupby(["cls2", "pcq", "dist"]).bins.sum()
rows = []
for focal in ["me3_only", "active", "ub_other", "flank"]:
    if focal not in e.columns:
        continue
    d = (e[focal] - e["quiet"]).dropna().reset_index()
    d["w"] = [TT.get((focal, q, s), 0) for q, s in zip(d.pcq, d.dist)]
    d = d[d.w > 0]
    for pcAB, sel in [("all", d.pcq >= 0), ("B(q0-1)", d.pcq <= 1), ("mid(q2)", d.pcq == 2), ("A(q3-4)", d.pcq >= 3)]:
        x = d[sel]
        u = x.groupby(["mark", "age", "unit"]).apply(lambda z: np.average(z[0], weights=z.w), include_groups=False).rename("c").reset_index()
        for (mark, age), uu in u.groupby(["mark", "age"]):
            rows.append({"focal": focal, "pc": pcAB, "mark": mark, "age": age, "mean": uu.c.mean(), "min": uu.c.min(),
                         "max": uu.c.max(), "n_units": len(uu), "n_neg": int((uu.c < 0).sum()),
                         "territory_Mb": x.drop_duplicates(["pcq", "dist"]).w.sum() * 50 / 1e6})
R = pd.DataFrame(rows)
R.to_csv(sys.argv[2], sep="\t", index=False)
R["cell"] = R["mean"].round(3).astype(str) + " [" + R.n_neg.astype(str) + "/" + R.n_units.astype(str) + "]"
pd.set_option("display.width", 250)
print(R.pivot_table(index=["focal", "mark", "age"], columns="pc", values="cell", aggfunc="first").to_string())
print(R.drop_duplicates(["focal", "pc"])[["focal", "pc", "territory_Mb"]].to_string(index=False))
