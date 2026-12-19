# research/reviews/opus_audit/code_main/verify/code/pseudocount_ctrl_dev.py
"""CM-F1 follow-up: is the uniform ctrl_dev shift after fixing the fragments a pseudocount effect?
ctrl_dev = log2 mean adult-control CPM - log2 mean P12-control CPM (temporal.py, all adult controls),
averaged over the canonical / neither groups of the 36 splits. Compare: half-pair P12 counts with the
0.5 pseudocount (original), half-pair with 0.25 (equivalent per-depth offset), all-pair with 0.5 (corrected)."""
import itertools
import numpy as np, pandas as pd
R = "/data2/codex/research/investigations/temporal_order/results/"
C0 = pd.read_csv(R + "peak_counts.tsv.gz", sep="\t", index_col=0)
L0 = pd.read_csv(R + "libraries.tsv", sep="\t", dtype={"date": str})
C1 = pd.read_csv("results/p12_p12_full_counts.tsv.gz", sep="\t", index_col=0)
L1 = L0.copy()
ck = pd.read_csv("results/temporal/verify_temporal_counter_check.tsv", sep="\t").set_index("library")
for n in ck.index:
    L1.loc[L1.name == n, "readable_total"] = ck.loc[n, "full_readable"]
def nm(L, mark, age, dates=None, geno=None):
    s = L[(L.mark == mark) & (L.age == age)]
    if dates is not None: s = s[s.date.isin(dates)]
    if geno is not None: s = s[s.genotype == geno]
    return list(s.name)
def eff(cpm, L, names):
    s = L[L.name.isin(names)]; v = []
    for _, g in s.groupby("date"):
        v.append(np.log2(cpm[g[g.genotype == "mut"].name].mean(axis=1)) - np.log2(cpm[g[g.genotype == "ctrl"].name].mean(axis=1)))
    return pd.concat(v, axis=1).mean(axis=1)
def run(C, L, pc_p12):
    pc = pd.Series(0.5, index=C.columns); pc[nm(L, "ub", "P12") + nm(L, "ac", "P12")] = pc_p12
    cpm = (C + pc) / L.set_index("name").readable_total * 1e6
    cpm05 = (C0 + 0.5) / L0.set_index("name").readable_total * 1e6  # adult selection unchanged
    base_ok = (C0[nm(L0, "ub", "adult")].sum(axis=1) >= 60) & (C0[nm(L0, "ac", "adult")].sum(axis=1) >= 60)
    dev = {m: np.log2(cpm[nm(L, m, "adult", geno="ctrl")].mean(axis=1)) - np.log2(cpm[nm(L, m, "P12", geno="ctrl")].mean(axis=1)) for m in ["ub", "ac"]}
    p12 = {m: eff(cpm, L, nm(L, m, "P12")) for m in ["ub", "ac"]}
    ud = sorted(L0[(L0.mark == "ub") & (L0.age == "adult")].date.unique()); ad = sorted(L0[(L0.mark == "ac") & (L0.age == "adult")].date.unique())
    rows = []
    for su in itertools.combinations(ud, 2):
        for sa in list(itertools.combinations(ad, 1)) + list(itertools.combinations(ad, 2)):
            sub_ = eff(cpm05, L0, nm(L0, "ub", "adult", su)); sac = eff(cpm05, L0, nm(L0, "ac", "adult", sa))
            for g, m in {"canonical": (sub_ >= 0.5) & (sac <= -0.5), "neither": (sub_.abs() < 0.15) & (sac.abs() < 0.15)}.items():
                m = m & base_ok
                rows.append({"group": g, "dev_ub": dev["ub"][m].mean(), "dev_ac": dev["ac"][m].mean(), "p12_ub": p12["ub"][m].mean(), "p12_ac": p12["ac"][m].mean()})
    return pd.DataFrame(rows).groupby("group").mean()
out = pd.concat({"half_pc0.5": run(C0, L0, 0.5), "half_pc0.25": run(C0, L0, 0.25), "full_pc0.5": run(C1, L1, 0.5)})
out.to_csv("results/pseudocount_ctrl_dev.tsv", sep="\t")
print(out.round(4).to_string())
