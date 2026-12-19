# research/investigations/temporal_order/code/level_strata.py
"""Adult ub/ac genotype effects at control H3K27ac elements by deciles of control H3K27ac level
(separate assay) and by control ub level measured on dates disjoint from the effect estimate."""
import numpy as np, pandas as pd
R = "/data2/codex/research/investigations/temporal_order/results/"
C = pd.read_csv(R + "peak_counts.tsv.gz", sep="\t", index_col=0)
L = pd.read_csv(R + "libraries.tsv", sep="\t", dtype={"date": str})
E = pd.read_csv(R + "element_effects.tsv.gz", sep="\t", index_col=0)
E = E[E.base_ok]
cpm = (C.loc[E.index] + 0.5) / L.set_index("name").readable_total * 1e6
def eff(names):
    s = L[L.name.isin(names)]; v = []
    for d, g in s.groupby("date"):
        if set(g.genotype) != {"ctrl", "mut"}: continue
        v.append(np.log2(cpm[g[g.genotype == "mut"].name].mean(axis=1)) - np.log2(cpm[g[g.genotype == "ctrl"].name].mean(axis=1)))
    return pd.concat(v, axis=1).mean(axis=1)
ub = L[(L.mark == "ub") & (L.age == "adult")]
A = ["2023-09-27", "2024-07-25"]; B = ["2024-01-03", "2025-05-14"]
out = []
for sel, hold in [(A, B), (B, A)]:
    lvl_ub = np.log2(cpm[ub[ub.date.isin(sel) & (ub.genotype == "ctrl")].name].mean(axis=1))
    e_ub = eff(list(ub[ub.date.isin(hold)].name))
    lvl_ac = np.log2(E.ctrl_adult_ac_cpm)
    for nm, lv in [("ctrl_ac_level", lvl_ac), ("ctrl_ub_level_seldates", lvl_ub)]:
        q = pd.qcut(lv, 10, labels=False)
        g = pd.DataFrame({"q": q, "ub_eff_heldout": e_ub, "ac_eff": E.adult_ac, "p12_ub": E.p12_ub, "p12_ac": E.p12_ac, "dev_ub": E.ctrl_dev_ub, "dev_ac": E.ctrl_dev_ac}).groupby("q").mean()
        g["stratifier"] = nm; g["split"] = "|".join(sel); out.append(g.reset_index())
D = pd.concat(out); D.to_csv(R + "level_strata.tsv", sep="\t", index=False)
print(D.groupby(["stratifier", "q"]).mean(numeric_only=True).round(3).to_string())
