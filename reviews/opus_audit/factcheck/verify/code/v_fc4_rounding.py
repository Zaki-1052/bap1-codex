# research/reviews/opus_audit/factcheck/verify/code/v_fc4_rounding.py
"""Independent check of FC4 (rounding) and FC8 (ESC calibration variants): read or recompute each source value myself."""
import sys
import numpy as np, pandas as pd
U = "/data2/codex/research/investigations/ub_composition/"
out = []
def rec(name, stated, val, src):
    out.append({"value": name, "stated": stated, "source_value": round(float(val), 5), "round2": f"{val:+.2f}",
                "stated_is_correct_rounding": f"{val:+.2f}".replace("-", "−") == stated, "source": src})
# 1 lab-scale DiffBind-lost peaks, mean over dates
d = pd.read_csv(U + "lab_trace/results/date_effects.tsv", sep="\t")
print("scales:", d.scale.unique().tolist())
for sc in d.scale.unique():
    print(sc, "ub_up", round(d[d.scale == sc].ub_up.mean(), 4), "ub_down", round(d[d.scale == sc].ub_down.mean(), 4), "n", (d.scale == sc).sum())
lab = d[(d.scale == "lab_rnorm") & (d.date != "mean_over_dates")]
assert len(lab) == 4, lab
rec("lab-scale DiffBind lost peaks (report l.19)", "−0.79", lab.ub_down.mean(), "lab_trace/results/date_effects.tsv lab_rnorm, mean of 4 dates")
rec("lab-scale DiffBind gained peaks (report l.19)", "+0.44", lab.ub_up.mean(), "lab_trace/results/date_effects.tsv lab_rnorm, mean of 4 dates")
# 2-3 adult H3K27me3 from raw pair counts (own computation)
c = pd.read_csv(U + "other_assays/results/counts_H3K27me3_adult_pairs.tsv", sep="\t", dtype={"date": str, "pair": str})
R = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
tot = c[[f"n_{k}" for k in R]].sum(axis=1)
sh = pd.DataFrame({k: c[f"n_{k}"] / tot for k in R})
sh["quiet"] = sh.quiet_inter + sh.quiet_genic; sh["ov_up"] = c.n_ov_up / tot
sh["pair"], sh["g"] = c.pair, c.genotype
E = pd.DataFrame({p: np.log2(g[g.g == "mut"].iloc[0, :-2].astype(float).to_numpy() / g[g.g == "ctrl"].iloc[0, :-2].astype(float).to_numpy())
                  for p, g in sh.groupby("pair")}, index=sh.columns[:-2]).T
print(E[["me3_only", "ov_up", "active", "quiet"]].round(4).to_string())
rec("adult H3K27me3 ub-up share (report l.116)", "+0.56", E.ov_up.mean(), "own, counts_H3K27me3_adult_pairs.tsv")
rec("adult H3K27me3 quiet share (report l.116)", "+0.06", E.quiet.mean(), "own, counts_H3K27me3_adult_pairs.tsv")
rec("adult H3K27me3 domains share (report l.116)", "−0.24", E.me3_only.mean(), "own, counts_H3K27me3_adult_pairs.tsv")
rec("adult H3K27me3 active share (report l.116)", "+0.64", E.active.mean(), "own, counts_H3K27me3_adult_pairs.tsv")
kn = pd.read_csv(U + "other_assays/results/key_numbers.tsv", sep="\t")
v = kn[(kn.assay == "H3K27me3_adult") & (kn.quantity == "adj_me3_only")]["mean"].iloc[0]
rec("adult H3K27me3 domains after signal-fraction scaling (report l.40, l.116)", "−0.21", v, "other_assays/results/key_numbers.tsv adj_me3_only (not recomputed)")
# 4 P12 Hox raw share
h = pd.read_csv(U + "results/hox_snr_check.tsv", sep="\t")
rec("P12 H2AK119ub Hox share (report l.62)", "−0.45", h[h.assay == "H2AK119ub_P12"].log2_share_ratio.mean(), "results/hox_snr_check.tsv mean of 4 pairs")
rec("adult H2AK119ub Hox share (report l.62)", "−0.63", h[h.assay == "H2AK119ub_adult_reference"].log2_share_ratio.mean(), "results/hox_snr_check.tsv mean of 6 pairs")
# 5 quiet >500 kb: from my FC2 output
q = pd.read_csv(sys.argv[2], sep="\t")
rec("quiet intergenic >500 kb (report l.65, l.113)", "−0.29", q[(q.set == "quiet_only") & (q.dist == ">500kb")]["mean"].iloc[0], "own, v_fc2_panelB_effects.tsv")
rec("quiet intergenic 5-10 kb (report l.113)", "+0.36", q[(q.set == "quiet_only") & (q.dist == "5-10kb")]["mean"].iloc[0], "own, v_fc2_panelB_effects.tsv")
# 6 ESC H3K27me3 domains: share, rx, fly
e = pd.read_csv(U + "esc_control/results/pair_effects.tsv", sep="\t")
em = e[(e.mark == "tri") & (e.group == "me3_only") & (e["mode"] == "all") & (e["mask"] == "esc")]
assert len(em) == 2, em
print("ESC H3K27me3 me3_only rows:\n", em[["mark", "pair", "log2_share", "log2_rx", "log2_fly"]].round(4).to_string(index=False))
for _, r in em.iterrows():
    rec(f"ESC H3K27me3 domain share {r.pair}", {"rep1": "−0.58", "rep2": "−0.36"}[r.pair], r.log2_share, "esc_control/results/pair_effects.tsv")
    rec(f"ESC H3K27me3 domain rx-calibrated {r.pair}", {"rep1": "−0.12", "rep2": "+0.23"}[r.pair], r.log2_rx, "esc_control/results/pair_effects.tsv")
    rec(f"ESC H3K27me3 domain fly-only {r.pair} (FC8 alternative)", "n/a", r.log2_fly, "esc_control/results/pair_effects.tsv")
O = pd.DataFrame(out)
print(O.to_string(index=False))
O.to_csv(sys.argv[1], sep="\t", index=False)
# --- appended: could +0.44 / -0.79 come from depth-scale DiffBind values plus the per-date lab offset? ---
de = pd.read_csv(U + "results/date_effects.tsv", sep="\t"); de = de[de.mark == "H2AK119ubLate"].set_index("date")
off = pd.read_csv(U + "results/lab_scale_effects.tsv", sep="\t"); off = off[off["class"] == "readable"].set_index("date").lab_scale
assert set(de.index) == set(off.index) and len(off) == 4
print("depth ov_up mean", round(de.ov_up.mean(), 4), "ov_down mean", round(de.ov_down.mean(), 4), "| mean offset", round(off.mean(), 4))
print("depth + offset: ov_up", round((de.ov_up + off).mean(), 4), "ov_down", round((de.ov_down + off).mean(), 4))
print("lab_trace lab_rnorm (track-based): ov_up", round(lab.ub_up.mean(), 4), "ov_down", round(lab.ub_down.mean(), 4))
print("lab_trace README l.119 prints +0.445 / -0.783; freshread replacement text proposed +0.45 / -0.78")
