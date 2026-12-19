# research/reviews/opus_audit/factcheck/code/panelD_check.py
"""Recompute main-figure panel D (figure_main.py, block D) and test the 'different collection dates' wording.

Panel D ranks 19,050 control H3K27ac elements by the control H3K27ac level of ONE adult H3K27ac collection date
and averages, per decile, (i) the H3K27ac genotype effect from the OTHER H3K27ac dates and (ii) the H2AK119ub
genotype effect from ALL four H2AK119ub dates. One H2AK119ub date (2024-01-03) is also an H3K27ac date and the
public metadata give the same sex, age (P68) and birth date for both libraries, so in one of the three splits the
ub change shares a collection date (probably the same animals) with the level. Variants:
  as_published : exact replica of figure_main.py panel D (must reproduce results/figure_panelD.tsv)
  ub_excl_level_date : drop the ub pair collected on the level-defining date, if any
  ub_disjoint_dates  : use only ub dates that are never H3K27ac dates (2023-09-27, 2024-07-25, 2025-05-14)
Usage: python -B panelD_check.py <out_tsv>
"""
import sys
import numpy as np
import pandas as pd

T = "/data2/codex/research/investigations/temporal_order/results/"
PUB = "/data2/codex/research/investigations/ub_composition/results/figure_panelD.tsv"
PC = pd.read_csv(T + "peak_counts.tsv.gz", sep="\t", index_col=0)
LB = pd.read_csv(T + "libraries.tsv", sep="\t", dtype={"date": str})
EE = pd.read_csv(T + "element_effects.tsv.gz", sep="\t", index_col=0)
EE = EE[EE.base_ok]
cpm = (PC.loc[EE.index] + 0.5) / LB.set_index("name").readable_total * 1e6


def eff(names):
    s_ = LB[LB.name.isin(names)]
    v = []
    for _, g_ in s_.groupby("date"):
        if set(g_.genotype) != {"ctrl", "mut"}:
            continue
        v.append(np.log2(cpm[g_[g_.genotype == "mut"].name].mean(axis=1)) - np.log2(cpm[g_[g_.genotype == "ctrl"].name].mean(axis=1)))
    return pd.concat(v, axis=1).mean(axis=1)


acL = LB[(LB.mark == "ac") & (LB.age == "adult")]
ubL = LB[(LB.mark == "ub") & (LB.age == "adult")]
ac_dates = set(acL.date)
rows = []
for variant in ["as_published", "ub_excl_level_date", "ub_disjoint_dates"]:
    curves = []
    for dsel in sorted(acL.date.unique()):
        lvl = np.log2(cpm[acL[(acL.date == dsel) & (acL.genotype == "ctrl")].name].mean(axis=1))
        q = pd.qcut(lvl, 10, labels=False)
        ac_h = eff(list(acL[acL.date != dsel].name))
        if variant == "as_published":
            ub_names = list(ubL.name)
        elif variant == "ub_excl_level_date":
            ub_names = list(ubL[ubL.date != dsel].name)
        else:
            ub_names = list(ubL[~ubL.date.isin(ac_dates)].name)
        ub_e = eff(ub_names)
        curves.append(pd.DataFrame({"q": q, "ub": ub_e, "ac": ac_h}).groupby("q").mean())
    S = sum(curves) / len(curves)
    for qq, r in S.iterrows():
        rows.append({"variant": variant, "decile": int(qq) + 1, "ub": r.ub, "ac": r.ac})
out = pd.DataFrame(rows)
pub = pd.read_csv(PUB, sep="\t", index_col=0)
rep = out[out.variant == "as_published"].set_index("decile")
dmax = max(abs(rep.ub.to_numpy() - pub.ub.to_numpy()).max(), abs(rep.ac.to_numpy() - pub.ac.to_numpy()).max())
print("n elements", len(EE), "| ac dates", sorted(ac_dates), "| ub dates", sorted(set(ubL.date)))
print("max |replica - figure_panelD.tsv| =", dmax)
if dmax > 1e-9:
    raise SystemExit("replica does not reproduce figure_panelD.tsv")
out.to_csv(sys.argv[1], sep="\t", index=False)
print(out.pivot(index="decile", columns="variant", values="ub").round(3).to_string())
