# research/investigations/ub_composition/code/figure_main.py
"""Main figure for O1/O3: where H2AK119ub share goes after Bap1 loss, and what the lab scale does.

A. log2 mutant/control by class on the depth (share) scale vs the lab's percentile scale (plotted tracks).
B. Share change vs distance to the nearest control H3K27ac peak, for bins outside control H3K27me3 peaks and
   DiffBind H2AK119ub peaks (sensitivity/). These strata still include flank, other ub-peak, active and
   DiffBind-invariant bins, so they are not "unmarked chromatin".
C. Polycomb domains minus comparator: the answer depends on the comparator.
D. ub gain and H3K27ac change at control H3K27ac elements by control H3K27ac decile (held-out dates).
Points are collection dates (A, B) or splits/units (C) as labelled. Static figure, light background.

Revised after the Opus closing audit (December 19, 2026, final render 21:45 UTC; research/reviews/opus_audit/docfix/):
panel B note names the bins shown; panel C equal-density row now reads the audit verifier's matched-density table
(code_delegates_1/verify/results/v7_density_unit_summary.tsv) and shows the reconciled range -0.28 to -0.41;
panel C row labels follow OPUS_REPORT.md ("unmarked"). No other input changed.
"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = "/data2/codex/research/investigations/ub_composition/"
T = "/data2/codex/research/investigations/temporal_order/results/"
BLUE, ORANGE, AQUA, GRAY, INK, INK2 = "#257de0", "#f47230", "#00b894", "#9a9a9a", "#191919", "#666666"
plt.rcParams.update({"font.size": 8, "axes.edgecolor": "#bdbdbd", "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False, "font.family": "DejaVu Sans"})
fig, ax = plt.subplots(2, 2, figsize=(10.8, 7.8))

# A
L = pd.read_csv(R + "results/lab_scale_effects.tsv", sep="\t")
order = ["active", "ub_other", "flank", "quiet_inter", "quiet_genic", "me3_only"]
names = {"active": "Control active sites", "ub_other": "Other control ub peaks", "flank": "Within 5 kb of peaks",
         "quiet_inter": "Quiet intergenic", "quiet_genic": "Quiet gene bodies", "me3_only": "H3K27me3-only domains"}
a = ax[0, 0]
for j, (scale, col, lab) in enumerate([("share_scale", BLUE, "Share of library (depth)"), ("lab_scale", ORANGE, "Lab percentile scale")]):
    for i, c in enumerate(order):
        v = L[L["class"] == c][scale].to_numpy()
        y = i + (j - 0.5) * 0.3
        a.scatter(v, np.full(v.size, y), s=14, color=col, alpha=0.55, linewidths=0, zorder=3)
        a.plot([v.mean()] * 2, [y - 0.12, y + 0.12], color=col, lw=2.5, zorder=4, label=lab if i == 0 else None)
a.axvline(0, color=GRAY, lw=0.8)
a.set_yticks(range(len(order)), [names[c] for c in order])
a.invert_yaxis()
a.set_xlabel("log2 mutant / control (adult H2AK119ub)")
a.set_title("A  The lab scale subtracts ~0.28 from every class", loc="left", fontsize=9, color=INK)
a.legend(frameon=False, loc="upper left", fontsize=7)
a.text(0.01, -0.17, "Dots: 4 collection dates; bars: mean. Lab scale from the plotted rnorm tracks.", transform=a.transAxes, fontsize=6.5, color=INK2)

# B
D = pd.read_csv(R + "sensitivity/results/distance_date_effects.tsv", sep="\t")
D = D[D.exclusion == "excl_ctrl_me3_and_diffbind_ub"]
strata = ["0-0.5kb", "0.5-1kb", "1-2kb", "2-5kb", "5-10kb", "10-20kb", "20-50kb", "50-100kb", "100-200kb", "200-500kb", ">500kb"]
b = ax[0, 1]
for gs, col, lab in [("intergenic", BLUE, "Intergenic"), ("genic", ORANGE, "Inside gene spans")]:
    s = D[(D.gene_set == gs) & D.distance.isin(strata)]
    m = s.groupby("distance").log2_mut_ctrl.mean().reindex(strata)
    for k, st in enumerate(strata):
        v = s[s.distance == st].log2_mut_ctrl.to_numpy()
        b.scatter(np.full(v.size, k), v, s=10, color=col, alpha=0.45, linewidths=0)
    b.plot(range(len(strata)), m.to_numpy(), color=col, lw=2, label=lab)
b.axhline(0, color=GRAY, lw=0.8)
b.set_xticks(range(len(strata)), strata, rotation=45, ha="right")
b.set_xlabel("Distance to nearest control H3K27ac peak")
b.set_ylabel("log2 mutant / control share")
b.set_title("B  Up near active elements, down far away", loc="left", fontsize=9, color=INK)
b.legend(frameon=False, fontsize=7, loc="lower left")
b.text(0.40, 0.97, "Bins outside control H3K27me3\nand DiffBind H2AK119ub peaks;\nincludes flank, active and\n"
       "other ub-peak bins.\nDots: 4 collection dates.",
       transform=b.transAxes, fontsize=6.5, color=INK2, va="top")

# C
mc = pd.read_csv(R + "compartment/matched_contrasts.tsv", sep="\t")
mc = mc[(mc.focal == "me3_only") & (mc.mark == "ub") & (mc.age == "adult")].set_index("pc")
de = pd.read_csv(R + "results/date_effects.tsv", sep="\t")
de = de[de.mark == "H2AK119ubLate"]
# Equal control density: closing-audit verifier table (midpoint shares). Range = decile means (deciles 4-7, 6 splits)
# over per-bin and per-non-N-base density matching with the strict5 and held-out quiet filters; dot = the least
# assumption-laden version (held-out filter, per non-N base, deciles 4-6). Replaces lab_trace's split range.
V7 = "/data2/codex/research/reviews/opus_audit/code_delegates_1/verify/results/v7_density_unit_summary.tsv"
hd = pd.read_csv(V7, sep="\t")
hd = hd[(hd.n_splits == 6) & hd.decile.between(4, 7)]
hd_pref = hd[(hd.unit == "per_nonN_base") & (hd.quiet_subset == "heldout_mutpeaks") & hd.decile.isin([4, 5, 6])].diff_mean.mean()
hd_lo, hd_hi = hd.diff_mean.min(), hd.diff_mean.max()
assert (round(hd_lo, 2), round(hd_hi, 2)) == (-0.41, -0.28), (hd_lo, hd_hi)  # reconciled range in OPUS_REPORT.md
esc = pd.read_csv(R + "esc_control/results/contrasts.tsv", sep="\t")
esc = esc[(esc["mark"] == "ub") & (esc["mode"] == "all") & (esc["mask"] == "esc") & (esc["contrast"] == "me3_only-quiet")].estimate.to_numpy()
kn = pd.read_csv(R + "other_assays/results/key_numbers.tsv", sep="\t")
adj = kn[(kn.assay == "H2AK119ub_adult_reference") & (kn.quantity == "adj_me3_only")].iloc[0]
rows = [
    ("All unmarked chromatin", (de.me3_only - de.quiet).to_numpy(), BLUE),
    ("Intergenic unmarked chromatin", (de.me3_only - de.quiet_inter).to_numpy(), BLUE),
    ("Unmarked gene bodies", (de.me3_only - de.quiet_genic).to_numpy(), BLUE),
    ("Matched PC1 x distance, A", np.array([mc.loc["A(q3-4)", "min"], mc.loc["A(q3-4)", "mean"], mc.loc["A(q3-4)", "max"]]), AQUA),
    ("Matched PC1 x distance, B", np.array([mc.loc["B(q0-1)", "min"], mc.loc["B(q0-1)", "mean"], mc.loc["B(q0-1)", "max"]]), AQUA),
    ("Equal control density (held out)", np.r_[hd_lo, hd_pref, hd_hi], AQUA),
    ("ESC Bap1-KO, all unmarked (reference)", esc, GRAY),
]
c = ax[1, 0]
for i, (lab, v, col) in enumerate(rows):
    if col == BLUE:
        c.scatter(v, np.full(v.size, i), s=14, color=col, alpha=0.55, linewidths=0)
        c.plot([v.mean()] * 2, [i - 0.2, i + 0.2], color=col, lw=2.5)
    elif col == AQUA:
        c.plot([v.min(), v.max()], [i, i], color=col, lw=2)
        c.scatter([v[1] if v.size == 3 else v.mean()], [i], s=22, color=col, zorder=3)
    else:
        c.scatter(v, np.full(v.size, i), s=18, color=col, marker="D")
c.axvline(0, color=GRAY, lw=0.8)
c.set_yticks(range(len(rows)), [r[0] for r in rows])
c.invert_yaxis()
c.set_xlabel("Domains minus comparator, log2 mutant/control share")
c.set_title("C  Domain 'loss' depends on the comparator", loc="left", fontsize=9, color=INK)
c.text(0.01, -0.17, "Blue dots: dates. Aqua, matched rows: mean and range over 4 dates. Aqua, equal density: range of decile\n"
       "means over 4 matching variants (-0.41 to -0.28); dot = held-out filter, per non-N base. Gray: two ESC pairs.",
       transform=c.transAxes, fontsize=6.5, color=INK2, va="top")

# D  stratify by control H3K27ac level from one ac collection date; measure ub (all ub dates) and ac (other ac dates)
PC = pd.read_csv(T + "peak_counts.tsv.gz", sep="\t", index_col=0)
LB = pd.read_csv(T + "libraries.tsv", sep="\t", dtype={"date": str})
EE = pd.read_csv(T + "element_effects.tsv.gz", sep="\t", index_col=0)
EE = EE[EE.base_ok]
cpm = (PC.loc[EE.index] + 0.5) / LB.set_index("name").readable_total * 1e6
def eff(names):
    s_ = LB[LB.name.isin(names)]; v = []
    for _, g_ in s_.groupby("date"):
        if set(g_.genotype) != {"ctrl", "mut"}: continue
        v.append(np.log2(cpm[g_[g_.genotype == "mut"].name].mean(axis=1)) - np.log2(cpm[g_[g_.genotype == "ctrl"].name].mean(axis=1)))
    return pd.concat(v, axis=1).mean(axis=1)
acL = LB[(LB.mark == "ac") & (LB.age == "adult")]; ubL = LB[(LB.mark == "ub") & (LB.age == "adult")]
ub_all = eff(list(ubL.name))
curves = []
for dsel in sorted(acL.date.unique()):
    lvl = np.log2(cpm[acL[(acL.date == dsel) & (acL.genotype == "ctrl")].name].mean(axis=1))
    q = pd.qcut(lvl, 10, labels=False)
    ac_h = eff(list(acL[acL.date != dsel].name))
    curves.append(pd.DataFrame({"q": q, "ub": ub_all, "ac": ac_h}).groupby("q").mean())
S = sum(curves) / len(curves)
S.to_csv(R + "results/figure_panelD.tsv", sep="\t")
d = ax[1, 1]
d.plot(S.index + 1, S.ub, color=BLUE, lw=2, marker="o", ms=4, label="H2AK119ub")
d.plot(S.index + 1, S.ac, color=ORANGE, lw=2, marker="o", ms=4, label="H3K27ac (held-out dates)")
d.axhline(0, color=GRAY, lw=0.8)
d.set_xticks(range(1, 11))
d.set_xlabel("Control H3K27ac decile (1 = lowest)")
d.set_ylabel("log2 mutant / control share")
d.set_title("D  Gain scales with element activity", loc="left", fontsize=9, color=INK)
d.legend(frameon=False, fontsize=7, loc="lower left")
d.text(0.01, 0.95, "19,050 elements; level from 1 ac date, 3 splits", transform=d.transAxes, fontsize=6.5, color=INK2)
fig.tight_layout(h_pad=2.6, w_pad=2.2)
for ext in ["pdf", "png"]:
    fig.savefig(R + f"figures/ub_composition_main.{ext}", dpi=200)
print("saved")
