# research/reviews/opus_audit/factcheck/verify/code/v_fc3_panelD.py
"""Independent check of FC3: does panel D's ub curve share a collection date with the level library, and how much
does that matter? Own implementation from temporal_order/results (peak_counts, libraries, element_effects.base_ok).
Decile boundaries: pandas qcut of log2 mean control-ac CPM of one ac date (as in figure_main.py).
Variants: published; ub excluding the level date only when it is a ub date; ub from dates never used for ac;
and per-ub-date curves under each level split, to separate a shared-animal effect from date heterogeneity."""
import sys
import numpy as np, pandas as pd
T = "/data2/codex/research/investigations/temporal_order/results/"
PC = pd.read_csv(T + "peak_counts.tsv.gz", sep="\t", index_col=0)
LB = pd.read_csv(T + "libraries.tsv", sep="\t", dtype={"date": str})
ok = pd.read_csv(T + "element_effects.tsv.gz", sep="\t", index_col=0, usecols=["id", "base_ok"])
ids = ok.index[ok.base_ok.astype(bool)]
print("elements", len(ids))
cpm = PC.loc[ids, LB.name].add(0.5).div(LB.set_index("name").readable_total, axis=1) * 1e6
A = LB[LB.age == "adult"]
ac, ub = A[A.mark == "ac"], A[A.mark == "ub"]
def date_eff(lib, date):
    s = lib[lib.date == date]
    return np.log2(cpm[s[s.genotype == "mut"].name].mean(axis=1)) - np.log2(cpm[s[s.genotype == "ctrl"].name].mean(axis=1))
ubd = {d: date_eff(ub, d) for d in sorted(ub.date.unique())}
acd = {d: date_eff(ac, d) for d in sorted(ac.date.unique())}
print("ac dates", list(acd), "ub dates", list(ubd), "shared", sorted(set(acd) & set(ubd)))
res = {}
per = []
for lev in sorted(acd):
    lvl = np.log2(cpm[ac[(ac.date == lev) & (ac.genotype == "ctrl")].name].mean(axis=1))
    q = pd.qcut(lvl, 10, labels=False) + 1
    acH = pd.concat([acd[d] for d in acd if d != lev], axis=1).mean(axis=1)
    variants = {
        "published": list(ubd),
        "excl_level_date": [d for d in ubd if d != lev],
        "disjoint_dates": [d for d in ubd if d not in acd],
    }
    for v, ds in variants.items():
        u = pd.concat([ubd[d] for d in ds], axis=1).mean(axis=1)
        res.setdefault(v, []).append(pd.DataFrame({"q": q, "ub": u, "ac": acH}).groupby("q").mean())
    for d in ubd:
        c = ubd[d].groupby(q).mean()
        per.append({"level_date": lev, "ub_date": d, "dec1": c.loc[1], "dec10": c.loc[10], "slope_10_minus_1": c.loc[10] - c.loc[1]})
out = []
for v, L in res.items():
    S = sum(L) / len(L)
    for qq, r in S.iterrows():
        out.append({"variant": v, "decile": qq, "ub": r.ub, "ac": r.ac})
O = pd.DataFrame(out)
W = O.pivot(index="decile", columns="variant", values="ub")
print(W.round(4).to_string())
pub = pd.read_csv("/data2/codex/research/investigations/ub_composition/results/figure_panelD.tsv", sep="\t")
print("max |published replica - figure_panelD.tsv| ub:", float((W["published"].to_numpy() - pub.ub.to_numpy()).__abs__().max()),
      "ac:", float((O[O.variant == "published"].ac.to_numpy() - pub.ac.to_numpy()).__abs__().max()))
P = pd.DataFrame(per)
print("Per-ub-date curve endpoints under each level split:")
print(P.round(4).to_string(index=False))
print("Mean over level splits, by ub date:")
print(P.groupby("ub_date")[["dec1", "dec10", "slope_10_minus_1"]].mean().round(4).to_string())
O.to_csv(sys.argv[1], sep="\t", index=False); P.to_csv(sys.argv[2], sep="\t", index=False)
# --- appended: slopes of the three variants and the 2024-01-03 excess slope by level split ---
for v in ["published", "excl_level_date", "disjoint_dates"]:
    s = O[O.variant == v].set_index("decile").ub
    print(f"{v}: decile10 - decile1 = {s.loc[10] - s.loc[1]:.4f}")
for lev, g in P.groupby("level_date"):
    a = g.set_index("ub_date").slope_10_minus_1
    print(f"level split {lev}: 2024-01-03 ub slope minus mean of other ub dates = {a.loc['2024-01-03'] - a.drop('2024-01-03').mean():+.4f}")
