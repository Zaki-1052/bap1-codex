# research/reviews/opus_audit/factcheck/verify/code/v_fc2_panelB.py
"""Independent check of FC2 (panel B composition and plotted vs quoted values).
Code layout from sensitivity/code/count_variants.py l.58: code = lab + 8*(ovl + 4*(dac + 12*(tierN + 6*tierT))).
lab: 0 quiet_inter 1 quiet_genic 2 flank 3 ub_other 4 active 5 bivalent 6 me3_only 7 unreadable (composition.py).
ovl: 0 none 1 up 2 down 3 invariant (DiffBind adult ub). dac: 0 in H3K27ac peak, 1..11 distance classes.
I recompute: (1) per-date log2 mut/ctrl share for the panel-B set (lab not 5,6,7; ovl not 1,2) and the quiet-only set
(lab 0/1, ovl 0), intergenic (tierN 0), by distance class; shares over all readable fragments (lab != 7);
within-date: mean log2 mut - mean log2 ctrl. (2) fraction of control fragments and territory in the panel-B
set that is NOT quiet-without-DiffBind, by distance class and gene set."""
import sys
import numpy as np, pandas as pd
S = "/data2/codex/research/investigations/ub_composition/sensitivity/results/counts/"
LB = pd.read_csv("/data2/codex/research/investigations/temporal_order/results/libraries.tsv", sep="\t", dtype={"date": str})
LB = LB[(LB.mark == "ub") & (LB.age == "adult")].copy()
LB["srr"] = LB.path.str.extract(r"(SRR\d+)")[0]
assert len(LB) == 12 and LB.srr.notna().all()
D = ["in_peak", "0-0.5kb", "0.5-1kb", "1-2kb", "2-5kb", "5-10kb", "10-20kb", "20-50kb", "50-100kb", "100-200kb", "200-500kb", ">500kb"]
def dec(t):
    c = t.code.astype(np.int64).to_numpy()
    return t.assign(lab=c % 8, ovl=(c // 8) % 4, dac=(c // 32) % 12, tierN=(c // (32 * 12)) % 6)
rec = {}
for _, r in LB.iterrows():
    t = pd.read_csv(S + f"lab_{r.srr}.tsv.gz", sep="\t")
    t = dec(t[(t.variant == "q30_dedup") & (t.scheme == "main")])
    rec[r["name"]] = t
setB = lambda t: (~t.lab.isin([5, 6, 7])) & (~t.ovl.isin([1, 2]))
setQ = lambda t: t.lab.isin([0, 1]) & (t.ovl == 0)
inter = lambda t: t.tierN == 0
rows = []
for nm, t in rec.items():
    tot = t.loc[t.lab != 7, "count"].sum()
    for sname, f in [("panelB_set", setB), ("quiet_only", setQ)]:
        s = t[f(t) & inter(t)].groupby("dac")["count"].sum().reindex(range(12), fill_value=0) / tot
        for k in range(12):
            rows.append({"name": nm, "set": sname, "dist": D[k], "share": s[k]})
X = pd.DataFrame(rows).merge(LB[["name", "date", "genotype"]], on="name")
X["l2"] = np.log2(X.share)
g = X.groupby(["set", "dist", "date", "genotype"]).l2.mean().unstack("genotype")
eff = (g["mut"] - g["ctrl"]).rename("log2").reset_index()
summ = eff.groupby(["set", "dist"]).log2.agg(["mean", "min", "max"]).reset_index()
summ["dist"] = pd.Categorical(summ.dist, D); summ = summ.sort_values(["set", "dist"])
print("Per-date-mean log2 mut/ctrl, intergenic:")
print(summ.round(4).to_string(index=False))
# compare to delegate table
ref = pd.read_csv("/data2/codex/research/investigations/ub_composition/sensitivity/results/distance_date_effects.tsv", sep="\t")
ref = ref[(ref.gene_set == "intergenic") & ref.exclusion.isin(["excl_ctrl_me3_and_diffbind_ub", "quiet_only_no_diffbind"])]
ref = ref.assign(set=ref.exclusion.map({"excl_ctrl_me3_and_diffbind_ub": "panelB_set", "quiet_only_no_diffbind": "quiet_only"}))
m = eff.merge(ref.rename(columns={"distance": "dist"})[["set", "dist", "date", "log2_mut_ctrl"]], on=["set", "dist", "date"])
print("max |mine - delegate| over", len(m), "date rows:", float((m.log2 - m.log2_mut_ctrl).abs().max()))
# composition of control fragments
comp = []
for nm, t in rec.items():
    if LB.set_index("name").genotype[nm] != "ctrl":
        continue
    b = t[setB(t)].copy()
    b["gs"] = np.where(b.tierN == 0, "intergenic", "genic")
    b["isq"] = setQ(b)
    comp.append(b.groupby(["gs", "dac", "isq"])["count"].sum())
C = pd.concat(comp, axis=1).sum(axis=1).unstack("isq", fill_value=0)
C["frac_not_quiet"] = C[False] / (C[False] + C[True])
C = C.reset_index(); C["dist"] = [D[k] for k in C.dac]
terr = dec(pd.read_csv(S + "territory.tsv", sep="\t").query("scheme == 'main'").rename(columns={"bins": "count"}))
tb = terr[setB(terr)].copy(); tb["gs"] = np.where(tb.tierN == 0, "intergenic", "genic"); tb["isq"] = setQ(tb)
T = tb.groupby(["gs", "dac", "isq"])["count"].sum().unstack("isq", fill_value=0)
C = C.merge((T[False] / (T[False] + T[True])).rename("terr_frac_not_quiet").reset_index(), on=["gs", "dac"])
C = C[["gs", "dist", "frac_not_quiet", "terr_frac_not_quiet"]]
print("Fraction of the panel-B set that is not quiet-without-DiffBind (6 control libraries pooled):")
print(C.round(4).to_string(index=False))
far = C[C.dist.isin(["5-10kb", "10-20kb", "20-50kb", "50-100kb"])]
print("5-100 kb range of frac_not_quiet (both gene sets):", round(far.frac_not_quiet.min(), 4), round(far.frac_not_quiet.max(), 4))
print(">500kb:", C[C.dist == ">500kb"].round(4).to_string(index=False))
summ.to_csv(sys.argv[1], sep="\t", index=False)
C.to_csv(sys.argv[2], sep="\t", index=False)
