# research/investigations/temporal_order/code/level_strata.py
"""Adult ub/ac genotype effects at control H3K27ac elements by deciles of control H3K27ac level
(separate assay) and by control ub level measured on dates disjoint from the effect estimate.

FIX, December 19, 2026 (Opus closing audit, code_main finding CM-F4): the H3K27ac stratifier and the
H3K27ac change are now held out, as in panel D of figure_main.py. The first version took the level from
all adult control H3K27ac libraries (E.ctrl_adult_ac_cpm) and the H3K27ac effect from all dates, which use
the same control libraries (regression to the mean). Now, for each H3K27ac collection date, the level comes
from that date's control libraries and the H3K27ac effect from the other H3K27ac dates. The stratifier is
renamed `ctrl_ac_level_onedate`; its split label is "ub:<ub selection dates>|ac:<level date>".
Not changed: the dev_ub/dev_ac columns (element_effects.tsv.gz, all adult controls) and the p12 columns;
under the H3K27ac stratifier dev_ac still shares the level date's control libraries.
"""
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
ac = L[(L.mark == "ac") & (L.age == "adult")]
A = ["2023-09-27", "2024-07-25"]; B = ["2024-01-03", "2025-05-14"]
out = []
for sel, hold in [(A, B), (B, A)]:
    lvl_ub = np.log2(cpm[ub[ub.date.isin(sel) & (ub.genotype == "ctrl")].name].mean(axis=1))
    e_ub = eff(list(ub[ub.date.isin(hold)].name))
    strata = [("ctrl_ub_level_seldates", lvl_ub, E.adult_ac, "|".join(sel))]
    # held-out H3K27ac stratifier (CM-F4 fix): level from one ac date's controls, ac effect from the other ac dates
    for dsel in sorted(ac.date.unique()):
        lvl_ac = np.log2(cpm[ac[(ac.date == dsel) & (ac.genotype == "ctrl")].name].mean(axis=1))
        ac_h = eff(list(ac[ac.date != dsel].name))
        strata.append(("ctrl_ac_level_onedate", lvl_ac, ac_h, "ub:" + "|".join(sel) + "|ac:" + dsel))
    for nm, lv, ac_e, split in strata:
        q = pd.qcut(lv, 10, labels=False)
        g = pd.DataFrame({"q": q, "ub_eff_heldout": e_ub, "ac_eff": ac_e, "p12_ub": E.p12_ub, "p12_ac": E.p12_ac, "dev_ub": E.ctrl_dev_ub, "dev_ac": E.ctrl_dev_ac}).groupby("q").mean()
        g["stratifier"] = nm; g["split"] = split; out.append(g.reset_index())
D = pd.concat(out); D.to_csv(R + "level_strata.tsv", sep="\t", index=False)
print(D.groupby(["stratifier", "q"]).mean(numeric_only=True).round(3).to_string())
