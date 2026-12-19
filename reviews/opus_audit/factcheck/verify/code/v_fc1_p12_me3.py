# research/reviews/opus_audit/factcheck/verify/code/v_fc1_p12_me3.py
"""Independent check of FC1: P12 H3K27me3 class-share changes by pair, from raw unique counts.
Shares use the seven readable classes as denominator (same as other_assays), but I also report a
variant with the all-fragment denominator (n_q30) to see whether the denominator choice matters."""
import sys
import numpy as np, pandas as pd
P = "/data2/codex/research/investigations/ub_composition/other_assays/results/counts_H3K27me3_P12_pairs.tsv"
df = pd.read_csv(P, sep="\t", dtype={"date": str, "pair": str})
R = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
tot = df[[f"n_{c}" for c in R]].sum(axis=1)
sh = pd.DataFrame({c: df[f"n_{c}"] / tot for c in R})
sh["quiet"] = sh.quiet_inter + sh.quiet_genic
sh["bound_all4"] = sh.ub_other + sh.active + sh.bivalent + sh.me3_only
sh["me3_bound"] = sh.bivalent + sh.me3_only     # classes defined by control H3K27me3 peaks
sh["ov_down"] = df.n_ov_down / tot
sh["ov_up"] = df.n_ov_up / tot
sh["pair"], sh["geno"], sh["date"], sh["sample"] = df.pair, df.genotype, df.date, df["sample"]
print(sh[["sample", "pair", "geno", "quiet", "bound_all4", "me3_only"]].round(4).to_string())
rows = []
for p, g in sh.groupby("pair"):
    m = g[g.geno == "mut"].iloc[0]; c = g[g.geno == "ctrl"].iloc[0]
    r = {"pair": p}
    for k in ["quiet", "flank", "ub_other", "active", "bivalent", "me3_only", "bound_all4", "me3_bound", "ov_up", "ov_down"]:
        r[k] = np.log2(m[k] / c[k])
    rows.append(r)
E = pd.DataFrame(rows).set_index("pair")
print(E.round(3).to_string())
print("pair means:\n", E.mean().round(3).to_string())
E.round(5).to_csv(sys.argv[1], sep="\t")
# --- appended: enrichment over territory in control libraries (does a pure weak-IP model predict the rises?) ---
terr = pd.read_csv("/data2/codex/research/investigations/ub_composition/results/counts_H2AK119ubLate_territory.tsv",
                   sep="\t", header=None, index_col=0)[1]
tr = sum(terr[f"bp_{c}"] for c in R)
for c in ["quiet", "flank", "ub_other", "active", "bivalent", "me3_only"]:
    t = (terr["bp_quiet_inter"] + terr["bp_quiet_genic"]) / tr if c == "quiet" else terr[f"bp_{c}"] / tr
    enr = (sh[sh.geno == "ctrl"].set_index("pair")[c] / t).round(2)
    print(f"control enrichment over territory, {c}:", enr.to_dict())
