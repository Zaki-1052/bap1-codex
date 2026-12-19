# research/reviews/opus_audit/code_main/code/p12_by_date_fixedfrag.py (audit copy: C and L from the corrected P12 recount; adult group definitions from the original element_effects; output to this folder)
"""Per-collection-date P12 effects at the held-out canonical groups (first split as example and all splits pooled by membership frequency)."""
import numpy as np, pandas as pd
R = "/data2/codex/research/investigations/temporal_order/results/"
F = "/data2/codex/research/reviews/opus_audit/code_main/results/temporal_fixedfrag/"
C = pd.read_csv(F + "peak_counts.tsv.gz", sep="\t", index_col=0)
L = pd.read_csv(F + "libraries.tsv", sep="\t", dtype={"date": str})
E = pd.read_csv(R + "element_effects.tsv.gz", sep="\t", index_col=0)
cpm = (C + 0.5) / L.set_index("name").readable_total * 1e6
# groups on full adult data (all dates) only for a per-date P12 display; held-out estimates are in heldout_summary.tsv
g = {"canonical": (E.adult_ub >= 0.5) & (E.adult_ac <= -0.5), "ubUp_acFlat": (E.adult_ub >= 0.5) & (E.adult_ac.abs() < 0.15),
     "acDown_ubFlat": (E.adult_ac <= -0.5) & (E.adult_ub.abs() < 0.15), "neither": (E.adult_ub.abs() < 0.15) & (E.adult_ac.abs() < 0.15)}
rows = []
for mark in ["ub", "ac"]:
    for age in ["P12", "adult"]:
        s = L[(L.mark == mark) & (L.age == age)]
        for d, gg in s.groupby("date"):
            if set(gg.genotype) != {"ctrl", "mut"}: continue
            eff = np.log2(cpm[gg[gg.genotype == "mut"].name].mean(axis=1)) - np.log2(cpm[gg[gg.genotype == "ctrl"].name].mean(axis=1))
            for k, m in g.items():
                m = m & E.base_ok
                rows.append({"mark": mark, "age": age, "date": d, "group": k, "n": int(m.sum()), "effect": eff[m].mean()})
D = pd.DataFrame(rows)
D.to_csv("/data2/codex/research/reviews/opus_audit/code_main/results/effects_by_date_fixedfrag.tsv", sep="\t", index=False)
print(D.pivot_table(index=["group"], columns=["mark", "age", "date"], values="effect").round(3).T.to_string())
