# research/investigations/ub_composition/code/compartment_summary.py
"""Unit-paired log2 mutant/control share by class x compartment (PC1 quintile) and distance stratum.

share = fragments in cell / fragments in readable classes of that library.
For a unit (collection date or same-run pair): mean log2 share over mutants - over controls.
Reports the mean over units, min/max and the number of units with negative sign.
"""
import glob
import numpy as np
import pandas as pd

D = "/data2/codex/research/investigations/ub_composition/compartment/"
C = pd.concat([pd.read_csv(f, sep="\t", dtype={"unit": str}) for f in sorted(glob.glob(D + "counts_*.tsv.gz"))])
C = C[C.cls != "unreadable"]
tot = C[C.pc_ref == "adultPC1"].groupby("name").n.sum()


def effects(df, keys, label):
    g = df.groupby(["name", "mark", "age", "unit", "genotype"] + keys).n.sum().reset_index()
    g["share"] = g.n / g.name.map(tot)
    g["l"] = np.log2(g.share.clip(lower=1e-12))
    m = g.groupby(["mark", "age", "unit", "genotype"] + keys).l.mean().unstack("genotype").dropna()
    m["eff"] = m["mut"] - m["ctrl"]
    e = m.eff.reset_index()
    s = e.groupby(["mark", "age"] + keys).eff.agg(mean="mean", min="min", max="max", n_units="count",
                                                     n_neg=lambda x: int((x < 0).sum())).reset_index()
    s["table"] = label
    return s, e


rows = []
A = C[C.pc_ref == "adultPC1"].copy()
P = C[C.pc_ref == "P13PC1"].copy()
quiet = A[A.cls.isin(["quiet_inter", "quiet_genic"])].assign(cls2="quiet")
# 1. quiet chromatin by adult control PC1 quintile (0 = most B, 4 = most A)
s1, e1 = effects(quiet[quiet.pcq >= 0], ["pcq"], "quiet_by_PC1q")
# 2. quiet by distance stratum
s2, e2 = effects(quiet, ["dist"], "quiet_by_dist")
# 3. quiet: distance x PC1 (A = q3-4, B = q0-1)
q2 = quiet[quiet.pcq >= 0].assign(pcAB=lambda d: np.where(d.pcq >= 3, "A", np.where(d.pcq <= 1, "B", "mid")))
s3, e3 = effects(q2, ["dist", "pcAB"], "quiet_dist_x_AB")
# 4. me3_only domains by PC1 quintile, and active by PC1 quintile
s4, e4 = effects(A[(A.cls == "me3_only") & (A.pcq >= 0)], ["pcq"], "me3only_by_PC1q")
s5, e5 = effects(A[(A.cls == "active") & (A.pcq >= 0)], ["pcq"], "active_by_PC1q")
# 6. P12 libraries with P13 PC1
s6, e6 = effects(P[P.cls.isin(["quiet_inter", "quiet_genic"]) & (P.pcq >= 0)], ["pcq"], "quiet_by_P13PC1q")
S = pd.concat([s1, s2, s3, s4, s5, s6])
E = pd.concat([e.assign(table=t) for e, t in [(e1, "quiet_by_PC1q"), (e2, "quiet_by_dist"), (e3, "quiet_dist_x_AB"),
                                                (e4, "me3only_by_PC1q"), (e5, "active_by_PC1q"), (e6, "quiet_by_P13PC1q")]])
S.to_csv(D + "summary.tsv", sep="\t", index=False)
E.to_csv(D + "unit_effects.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
for t in S.table.unique():
    x = S[S.table == t]
    keys = [k for k in ["pcq", "dist", "pcAB"] if x[k].notna().any()]
    print(f"\n== {t} (mean log2 mut/ctrl share; [n_neg/n_units])")
    x = x.assign(cell=x["mean"].round(3).astype(str) + " [" + x.n_neg.astype(int).astype(str) + "/" + x.n_units.astype(int).astype(str) + "]")
    print(x.pivot_table(index=["mark", "age"], columns=keys, values="cell", aggfunc="first").to_string())
