# research/reviews/opus_audit/factcheck/code/recompute.py
"""Recompute numbers stated in OPUS_REPORT.md (frozen md5 48178eef...) from the result tables they cite.

Each check prints: id | stated value(s) | recomputed value(s) | status. Status is MATCH when the recomputed value
rounds to the stated value at the stated precision, else MISMATCH. Only reads files; writes one TSV.
Usage: python -B recompute.py <out_tsv>
"""
import sys
import numpy as np
import pandas as pd

R = "/data2/codex/research/"
U = R + "investigations/ub_composition/"
TO = R + "investigations/temporal_order/results/"
rows = []


def chk(cid, where, stated, value, src, digits=2, note=""):
    vals = np.atleast_1d(np.asarray(value, dtype=float))
    st = np.atleast_1d(np.asarray(stated, dtype=float))
    ok = len(vals) == len(st) and all(abs(round(v, digits) - s) < 10 ** (-digits) / 2 + 1e-12 for v, s in zip(vals, st))
    rows.append({"id": cid, "where": where, "stated": ";".join(f"{s:+.{max(digits, 0)}f}" for s in st),
                 "recomputed": ";".join(f"{v:+.4f}" for v in vals), "status": "MATCH" if ok else "MISMATCH", "source": src, "note": note})


rd = lambda f, **k: pd.read_csv(f, sep="\t", **k)
# ---- finding 1: p99 and offsets
p99 = rd(U + "results/p99_other_marks.tsv")
for m, s in [("H2AK119ub", 8.49), ("H3K27ac", 33.71), ("H3K27me3", 25.08)]:
    v = p99[p99["mark"] == m].p99_labbins
    chk(f"p99_{m}", "R l.11", s, v.iloc[0], "results/p99_other_marks.tsv", note=f"{v.nunique()} distinct values over {len(v)} tracks")
off = rd(U + "results/p99_other_marks_offsets.tsv")
for m, s, rng in [("H3K27ac", 0.16, (-0.04, 0.35)), ("H3K27me3", 0.24, (0.16, 0.37))]:
    o = off[off["mark"] == m].offset
    chk(f"offset_{m}", "R l.14-15", [s, *rng], [o.mean(), o.min(), o.max()], "results/p99_other_marks_offsets.tsv")
chk("offset_table_other", "R l.110", [0.155, 0.236, 0.010], [off[off["mark"] == m].offset.mean() for m in ["H3K27ac", "H3K27me3", "ATAC"]],
    "results/p99_other_marks_offsets.tsv", digits=3)
L = rd(U + "results/lab_scale_effects.tsv")
ro = L[L["class"] == "readable"].set_index("date").lab_scale
chk("ub_offset_mean", "R l.13/109", -0.276, ro.mean(), "results/lab_scale_effects.tsv", digits=3)
chk("ub_offset_dates_table", "R l.109", [-0.299, -0.435, -0.170, -0.200], ro.to_numpy(), "results/lab_scale_effects.tsv (log2 of mean totals per date)", digits=3,
    note="report row matches reviews/opus_redteam/results/claim1_gate_offsets.tsv (mean of per-library log2) for 2024-07-25 (-0.1695); the two differ only in the within-date averaging rule")
gate = rd(R + "reviews/opus_redteam/results/claim1_gate_offsets.tsv").set_index("statistic")
g = gate.loc["log2 total (lab offset)", ["2023-09-27", "2024-01-03", "2024-07-25", "2025-05-14"]].astype(float)
chk("ub_offset_dates_gate", "R l.109", [-0.299, -0.435, -0.170, -0.200], g.to_numpy(), "reviews/opus_redteam/results/claim1_gate_offsets.tsv", digits=3)
ex1 = gate.loc["lab_set_autosomes_excl_ctrl_active_flank_p99", "offset_mean"]
ex2 = gate.loc["lab_set_autosomes_excl_ctrl_active_flank_ubother_p99", "offset_mean"]
tot = gate.loc["log2 total (lab offset)", "offset_mean"]
chk("offset_fraction_control_classes", "R l.13", [36, 58], [100 * (1 - ex1 / tot), 100 * (1 - ex2 / tot)], "claim1_gate_offsets.tsv", digits=0)
# lab vs depth class means
de = rd(U + "results/date_effects.tsv")
deu = de[de["mark"] == "H2AK119ubLate"]
lm = L.groupby("class").lab_scale.mean()
for c, s in [("me3_only", -0.165), ("quiet", -0.164), ("active", 0.33), ("flank", 0.161), ("ub_other", 0.199), ("quiet_inter", -0.126), ("quiet_genic", -0.210)]:
    chk(f"depth_{c}", "R l.18/24/166; U l.60-65", s, deu[c].mean(), "results/date_effects.tsv", digits=3 if abs(s * 1000) % 10 else 2)
ratios = {c: lm[c] / deu[c].mean() for c in ["me3_only", "quiet", "quiet_inter", "quiet_genic"]}
rows.append({"id": "lab_vs_depth_ratio", "where": "R l.18", "stated": "two to three times", "recomputed": ";".join(f"{k}:{v:.2f}" for k, v in ratios.items()),
             "status": "MATCH" if all(2 <= v <= 3.25 for v in ratios.values()) else "CHECK", "source": "lab_scale_effects + date_effects", "note": "range 2.3-3.2"})
chk("active_4of4", "R l.24", 4, (deu.active > 0).sum(), "results/date_effects.tsv", digits=0)
chk("diffbind_depth", "R l.19", [0.71, -0.51], [deu.ov_up.mean(), deu.ov_down.mean()], "results/date_effects.tsv")
lt = rd(U + "lab_trace/results/date_effects.tsv")
lt = lt[(lt.date == "mean_over_dates") & (lt.scale == "lab_rnorm")].iloc[0]
chk("diffbind_lab", "R l.19", [0.44, -0.79], [lt.ub_up, lt.ub_down], "lab_trace/results/date_effects.tsv (lab_rnorm)")
# ---- finding 2
pdp = rd(U + "results/figure_panelD.tsv")
chk("panelD_ub", "R l.25/112", [0.08, 0.46], [pdp.ub.iloc[0], pdp.ub.iloc[-1]], "results/figure_panelD.tsv")
chk("panelD_ac", "R l.25", [-0.12, -0.42], [pdp.ac.iloc[0], pdp.ac.iloc[-1]], "results/figure_panelD.tsv", note=f"most negative {pdp.ac.min():.3f} at decile {int(pdp.ac.idxmin()) + 1}")
hs = pd.read_csv(TO + "heldout_summary.tsv", sep="\t", header=[0, 1], index_col=0).loc["canonical_ubUp_acDown"]
chk("p12_canonical_ranges", "R l.28", [0.42, 0.48, -0.38, -0.45], [hs[("p12_ub", "min")], hs[("p12_ub", "max")], hs[("p12_ac", "max")], hs[("p12_ac", "min")]], "temporal_order/results/heldout_summary.tsv")
chk("adult_canonical_ranges", "R l.28", [0.83, 1.13, -1.02, -1.59], [hs[("adult_ub_heldout", "min")], hs[("adult_ub_heldout", "max")], hs[("adult_ac_heldout", "max")], hs[("adult_ac_heldout", "min")]], "heldout_summary.tsv")
chk("p12_fractions", "R l.28/122", [46, 33], [100 * hs[("p12_ub", "mean")] / hs[("adult_ub_heldout", "mean")], 100 * hs[("p12_ac", "mean")] / hs[("adult_ac_heldout", "mean")]], "heldout_summary.tsv", digits=0)
chk("n_canonical", "R l.28", 3650, hs[("n", "mean")], "heldout_summary.tsv", digits=-1)
sz = rd(TO + "summit_zone_effects.tsv")
sz = sz[(sz["mark"] == "ub") & (sz.len == "mono")].set_index("zone").log2_mut_ctrl_mean
rows.append({"id": "summit_profile", "where": "R l.26", "stated": "extends 1-2 kb beyond summits", "recomputed": "; ".join(f"{z}:{sz[z]:+.3f}" for z in ["center", "flank", "mid", "far"]),
             "status": "PARTLY", "source": "temporal_order/results/summit_zone_effects.tsv (center<150, flank 150-1000, mid 1000-2000, far 2000-3000 bp)", "note": "peaks at 1-2 kb, still +0.38 at 2-3 kb (window edge)"})
# ---- finding 3: H3K27me3
ov = rd(U + "other_assays/results/class_overlay_pair_effects.tsv")
me = ov[ov.assay == "H3K27me3_adult"]
chk("me3_active_up_pairs", "R l.34-37", [1.08, 1.33, 1.14, 0.99], me.active__up, "other_assays/results/class_overlay_pair_effects.tsv")
chk("me3_active_none_pairs", "R l.34-37", [0.31, 0.94, 0.25, 0.40], me.active__none, "class_overlay_pair_effects.tsv")
chk("me3_active_means", "R l.117", [1.14, 0.48], [me.active__up.mean(), me.active__none.mean()], "class_overlay_pair_effects.tsv")
ue = rd(U + "other_assays/results/unit_effects.tsv", dtype={"unit": str})
ue = ue[(ue.route == "pairs") & (ue.dedup == "unique") & (ue.unit_type == "pair")]
m3 = ue[ue.assay == "H3K27me3_adult"]
chk("me3_domain_pairs", "R l.40", [-0.25, -0.29, -0.09, -0.32], m3.me3_only, "other_assays/results/unit_effects.tsv")
chk("me3_classes", "R l.116", [-0.24, 0.56, 0.64, 0.06], [m3.me3_only.mean(), m3.ov_up.mean(), m3.active.mean(), m3.quiet.mean()], "unit_effects.tsv",
    note="ov_up 0.5548 and quiet 0.0547 were double-rounded via other_assays README (+0.555, +0.055)")
kn = rd(U + "other_assays/results/key_numbers.tsv")
k = lambda a, q: kn[(kn.assay == a) & (kn.route == "pairs") & (kn.quantity == q)].iloc[0]
chk("me3_vs_quiet_scaled", "R l.40/116", [-0.29, -0.21], [k("H3K27me3_adult", "me3_only_minus_quiet")["mean"], k("H3K27me3_adult", "adj_me3_only")["mean"]], "other_assays/results/key_numbers.tsv")
pp = rd(U + "other_assays/results/share_change_pp.tsv")
pp = pp[(pp.assay == "H3K27me3_adult") & (pp["class"] == "me3_only")].iloc[0]
chk("me3_share_pct", "R l.40", [34, 29], [pp.ctrl_mean_share_pct, pp.mut_mean_share_pct], "other_assays/results/share_change_pp.tsv", digits=0)
sel = rd(U + "results/me3_selection_check.tsv").groupby("set").domain_minus_quiet.mean()
chk("me3_region_sets", "R l.40", [-0.32, -0.34, -0.17], [sel["me3late2022"], sel["p12_ctrl"], sel["mut_adult"]], "results/me3_selection_check.tsv",
    note=f"like-for-like baseline (adult control peaks, same check) {sel['ctrl_adult']:+.3f}")
esc = rd(U + "esc_control/results/pair_effects.tsv")
t = esc[(esc["mark"] == "tri") & (esc["mode"] == "all") & (esc["mask"] == "esc") & (esc.group == "me3_only")]
chk("esc_me3_share", "R l.41", [-0.58, -0.36], t.log2_share, "esc_control/results/pair_effects.tsv")
chk("esc_me3_rx", "R l.41", [-0.12, 0.23], t.log2_rx, "esc_control/results/pair_effects.tsv (log2_rx: fly spike with input term)", note=f"fly-only variant log2_fly {t.log2_fly.round(3).tolist()}")
los = rd(U + "results/lab_scale_other_marks.tsv").set_index(["mark", "class"])
chk("other_marks_table", "R l.136-138", [0.84, 0.62, -0.04, -0.25, -0.04, -0.23],
    [los.loc[("H3K27me3", "active"), "lab_scale_pooled"], los.loc[("H3K27me3", "active"), "share_scale_pooled"], los.loc[("H3K27me3", "me3_only"), "lab_scale_pooled"],
     los.loc[("H3K27me3", "me3_only"), "share_scale_pooled"], los.loc[("H3K27ac", "active"), "lab_scale_pooled"], los.loc[("H3K27ac", "active"), "share_scale_pooled"]], "results/lab_scale_other_marks.tsv")
# comparator table
d = deu
chk("comparator_all_unmarked", "R l.49", -0.001, (d.me3_only - d.quiet).mean(), "results/date_effects.tsv", digits=3)
chk("comparators_inter_genic", "R l.50-51", [-0.04, 0.05], [(d.me3_only - d.quiet_inter).mean(), (d.me3_only - d.quiet_genic).mean()], "results/date_effects.tsv")
mc = rd(U + "compartment/matched_contrasts.tsv")
mc = mc[(mc.focal == "me3_only") & (mc["mark"] == "ub") & (mc.age == "adult")].set_index("pc")["mean"]
chk("comparator_matched", "R l.52-53", [-0.15, 0.21], [mc["A(q3-4)"], mc["B(q0-1)"]], "compartment/matched_contrasts.tsv")
hd = rd(U + "lab_trace/results/heldout_density_summary.tsv")
hd = hd[(hd.comparison == "me3_all vs quiet_strict5") & hd.decile.isin([4, 5, 6])]
chk("comparator_density", "R l.54", [-0.33, -0.38], [hd.diff_mean.max(), hd.diff_mean.min()], "lab_trace/results/heldout_density_summary.tsv",
    note=f"panel C bar spans split range {hd.diff_min.min():.3f} to {hd.diff_max.max():.3f}")
ig = rd(U + "results/igg_class_shares.tsv", index_col=0)
chk("unmarked_share_territory", "R l.57", [49, 70], [100 * ig.loc["quiet", "ub_ctrl"], 100 * ig.loc["quiet", "territory"]], "results/igg_class_shares.tsv", digits=0)
chk("igg_quiet_share", "R l.58", 69, 100 * ig.loc["quiet", "IgG_ctrl"], "results/igg_class_shares.tsv", digits=0)
e7 = ig.loc[["flank", "ub_other", "active", "bivalent", "me3_only", "quiet"], "IgG_ctrl_enrich"]
chk("igg_enrich_range", "R l.58", [0.95, 1.37], [e7.min(), e7.max()], "results/igg_class_shares.tsv", note=f"with quiet split, quiet_genic {ig.loc['quiet_genic', 'IgG_ctrl_enrich']:.3f}")
br = rd(U + "results/background_reference.tsv", index_col=0)
chk("pure_background", "R l.59", -0.004, np.log2(br.loc["mut", "domain_signal_per_background_read"] / br.loc["ctrl", "domain_signal_per_background_read"]), "results/background_reference.tsv", digits=3)
sw = rd(U + "results/igg_background_sweep.tsv").set_index("b").me3_minus_quiet
chk("signal_pool_range", "R l.60", [-0.57, 0.44], [k("H2AK119ub_adult_reference", "adj_me3_only")["mean"], sw.loc[0.5]], "key_numbers.tsv; results/igg_background_sweep.tsv",
    note=f"sweep continues to {sw.loc[0.55]:+.2f} at b=0.55 and {sw.loc[0.6]:+.2f} at b=0.60 (IgG-shape bound 0.66; mutant quiet_inter bound 0.60)")
ec = rd(U + "esc_control/results/contrasts.tsv")
ec = ec[(ec["mark"] == "ub") & (ec["mode"] == "all") & (ec["mask"] == "esc") & (ec.contrast == "me3_only-quiet")].estimate
chk("esc_ub_contrast", "R l.61", -0.44, ec.mean(), "esc_control/results/contrasts.tsv", note=f"pairs {ec.round(3).tolist()}")
# Hox and RING1B
chk("hox_ub", "R l.62/119", [-0.63, -0.45], [k("H2AK119ub_adult_reference", "hox")["mean"], k("H2AK119ub_P12", "hox")["mean"]], "key_numbers.tsv")
chk("hox_ring1b", "R l.62/119", [-0.66, -0.34], [k("RING1B_adult", "hox")["mean"], k("RING1B_adult", "adj_hox")["mean"]], "key_numbers.tsv")
chk("hox_me3", "R l.62/119", -0.07, k("H3K27me3_adult", "hox")["mean"], "key_numbers.tsv")
chk("ring1b_scaled", "R l.120", [-0.05, -0.34, -0.20, 0.40], [k("RING1B_adult", q)["mean"] for q in ["adj_me3_only", "adj_hox", "adj_ov_down", "adj_ov_up"]], "key_numbers.tsv",
    note="see reviews/opus_audit/settle_ctrl3: 2 of 4 RING1B 'mutants' show no Bap1 deletion")
hx = rd(U + "results/hox_snr_check.tsv")
p12 = hx[hx.assay == "H3K27me3_P12"].adj_hox
chk("hox_p12_me3_scaled", "R l.101", [-0.27, -0.10, -0.48], [p12.mean(), p12.max(), p12.min()], "results/hox_snr_check.tsv")
chk("hox_adult_me3_scaled", "R l.101", -0.02, hx[hx.assay == "H3K27me3_adult"].adj_hox.mean(), "results/hox_snr_check.tsv")
p12m = ue[ue.assay == "H3K27me3_P12"]
rows.append({"id": "p12_me3_weak_ip", "where": "R l.101", "stated": "quiet +0.20 while every bound class falls",
             "recomputed": "; ".join(f"{c}:{p12m[c].mean():+.3f}" for c in ["quiet", "me3_only", "bivalent", "ov_down", "active", "ub_other", "flank", "ov_up"])
             + f"; quiet by pair {p12m.quiet.round(3).tolist()}", "status": "MISMATCH", "source": "other_assays/results/unit_effects.tsv",
             "note": "active, ub_other, flank and ub-up rise; quiet +0.20 is carried by the 2024-12-06 pairs (2023-08-15 pairs ~0)"})
# finding 4
sd = rd(U + "sensitivity/results/distance_summary.tsv")
q = sd[(sd.exclusion == "quiet_only_no_diffbind") & (sd.gene_set == "intergenic")].set_index("distance").mean_over_dates
chk("quiet_distance", "R l.65/113", [0.36, -0.29], [q["5-10kb"], q[">500kb"]], "sensitivity/results/distance_summary.tsv (quiet_only_no_diffbind, intergenic)")
pb = sd[(sd.exclusion == "excl_ctrl_me3_and_diffbind_ub") & (sd.gene_set == "intergenic")].set_index("distance").mean_over_dates
rows.append({"id": "panelB_vs_text", "where": "R l.90 / panel B", "stated": "Beyond 5 kb the bins are unmarked chromatin", "recomputed": f"panel B intergenic 5-10kb {pb['5-10kb']:+.3f}, >500kb {pb['>500kb']:+.3f}; quiet-only {q['5-10kb']:+.3f}, {q['>500kb']:+.3f}",
             "status": "MISMATCH", "source": "sensitivity/results/distance_summary.tsv; factcheck/panelB_composition.tsv", "note": "see panelB_composition.tsv"})
rc = rd(U + "specific/results/regional_maps_correlations.tsv")
rc = rc[(rc.kind == "within_mark_between_dates") & rc.a.str.startswith("H2AK119ub")].pearson
chk("map_r", "R l.66/114", [0.91, 0.96], [rc.min(), rc.max()], "specific/results/regional_maps_correlations.tsv")
bm = rd(R + "reviews/opus_redteam/results/claim3_background_model.tsv")
b4 = bm[bm.features == "+k4 background"][["R2_a", "R2_b"]].to_numpy().ravel()
ball = bm[bm.features == "+all marks +lowq +readable"][["R2_a", "R2_b"]].to_numpy().ravel()
b1 = bm[bm.features == "ctrl_ub only"][["R2_a", "R2_b"]].to_numpy().ravel()
chk("map_variance_k4", "R l.68", [38, 50], [100 * b4.min(), 100 * b4.max()], "reviews/opus_redteam/results/claim3_background_model.tsv", digits=0,
    note=f"density only {100*b1.min():.0f}-{100*b1.max():.0f}%; +all marks {100*ball.min():.0f}-{100*ball.max():.0f}% (register '49-59%'); Opus spline 25-37% (logs/map_density_residual.log, U l.27)")
own = rd(U + "results/map_intergenic_rna_own.tsv")
rows.append({"id": "map_rna_own", "where": "R l.69/115", "stated": "-0.05 (SE 0.05)", "recomputed": own.to_string(index=False).replace("\n", " | "), "status": "MATCH", "source": "results/map_intergenic_rna_own.tsv", "note": ""})
# finding 5
ms = rd(U + "spike/results/expansion/mark_summary.tsv").set_index("mark")
chk("ecoli_ub", "R l.71/121", [0.23, -0.08, 0.53], [ms.loc["H2AK119ub", "date_mean_diff_log2"], ms.loc["H2AK119ub", "date_diff_ci95_lo"], ms.loc["H2AK119ub", "date_diff_ci95_hi"]], "spike/results/expansion/mark_summary.tsv")
dd = rd(U + "spike/results/expansion/date_differences.tsv")
chk("ecoli_me1", "R l.72/121", [-0.29, -0.30], dd[dd["mark"] == "H3K27me1"].diff_log2_mut_minus_ctrl, "spike/results/expansion/date_differences.tsv")
# Figure 1 reimplementation
rs = rd(U + "lab_trace/results/region_stats.tsv").set_index(["set", "scale"])
chk("fig1J", "R l.127", [-0.45, -0.15, -0.46, -0.15], [rs.loc[("me3late", "rnorm"), "ratio_of_sums_mean_over_dates"], rs.loc[("me3late", "depth_q30u"), "ratio_of_sums_mean_over_dates"],
    rs.loc[("quietwin", "rnorm"), "ratio_of_sums_mean_over_dates"], rs.loc[("quietwin", "depth_q30u"), "ratio_of_sums_mean_over_dates"]], "lab_trace/results/region_stats.tsv")
chk("fig1M_median", "R l.128", [-0.48, -0.20], [rs.loc[("pcgenes", "rnorm"), "median_lfc"], rs.loc[("pcgenes", "depth_all"), "median_lfc"]], "lab_trace/results/region_stats.tsv", note="q30u median -0.216")
chk("fig1M_pct_negative", "R l.128", [87, 68], [100 * rs.loc[("pcgenes", "rnorm"), "frac_negative"], 100 * rs.loc[("pcgenes", "depth_all"), "frac_negative"]], "lab_trace/results/region_stats.tsv", digits=0, note="q30u 69%")
chk("fig1M_aggregate", "R l.128", [-0.31, -0.01], [rs.loc[("pcgenes", "rnorm"), "ratio_of_sums_mean_over_dates"], rs.loc[("pcgenes", "depth_q30u"), "ratio_of_sums_mean_over_dates"]], "region_stats.tsv",
    note=f"depth_all gives {rs.loc[('pcgenes', 'depth_all'), 'ratio_of_sums_mean_over_dates']:+.4f}")
out = pd.DataFrame(rows)
out.to_csv(sys.argv[1], sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 90)
print(out[["id", "stated", "recomputed", "status"]].to_string(index=False))
print("\nMISMATCH/PARTLY:", (out.status != "MATCH").sum(), "of", len(out))
