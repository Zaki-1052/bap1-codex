# research/reviews/opus_audit/norm_compare/code/figure.py
"""Single summary figure for the retrospective-normalization comparison.

A  Adult genotype offset S (log2, mutant minus control, relative to depth) per method; points = collection
   dates, bar = mean over dates. Three marks.
B  ESC benchmark (Conway et al. Bap1-KO, ChIP-Rx): S per submission pair for each method versus the
   fly-calibrated value (vertical lines).
C  Adult H2AK119ub class-level genotype effect (log2) under each method = depth-scale share effect + S.
D  Adult H2AK119ub edgeR peak calls (FDR < 0.05) on the fixed consensus set as a function of a uniform
   offset S, with each method's mean S marked.
Inputs: results/adult_offsets_by_date.tsv, esc_benchmark.tsv, class_effects_summary.tsv,
        peak_calls_offset_sweep_{mark}.tsv, peak_calls_{mark}.tsv.
"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

from config import UNIT  # noqa: E402

RES = UNIT / "results"
FIG = UNIT / "figures"
TEXT, TEXT2, GRID = "#191919", "#666666", "#e5e5e5"
MARK_COL = {"H2AK119ub": "#257de0", "H3K27ac": "#f47230", "H3K27me3": "#00b894"}
LABELS = {
    "M0_ecoli_carryover": "E. coli carry-over (reference only)",
    "M2a_lab_tracks": "Lab percentile, plotted tracks",
    "M2b_lab_rule_fragments": "Lab percentile rule, fragments",
    "M3_tmm_peaks": "TMM, consensus peaks",
    "M1_depth": "Depth (library share)",
    "M9b_invariant_heldout": "Invariant set, genotype-stable (held out)",
    "M9a_invariant_heldout": "Invariant set, control-stable (held out)",
    "M7_csif": "ChIPseqSpikeInFree",
    "M5_median_ratio_bins10k": "Median of ratios, 10 kb bins",
    "M4a_tmm_bins10k": "TMM, all 10 kb bins",
    "M6a_unmarked_far100": "Unmarked chromatin >100 kb from peaks",
    "M4b_tmm_bins10k_peakfree": "TMM, peak-free 10 kb bins",
    "M6b_unmarked_far100_noDB": "Unmarked >100 kb, also >10 kb from DiffBind",
    "M8_bound_IgG1_q0.01": "Background bound, IgG shape (1st pct)",
    "M8_bound_input_own_q0.01": "Background bound, input shape (1st pct)",
    "M8_bound_territory_q0.01": "Background bound, uniform shape (1st pct)",
}
ADULT_M = ["M2a_lab_tracks", "M2b_lab_rule_fragments", "M3_tmm_peaks", "M7_csif", "M1_depth", "M9b_invariant_heldout",
           "M9a_invariant_heldout", "M5_median_ratio_bins10k", "M4a_tmm_bins10k", "M0_ecoli_carryover",
           "M6a_unmarked_far100", "M4b_tmm_bins10k_peakfree", "M6b_unmarked_far100_noDB", "M8_bound_IgG1_q0.01",
           "M8_bound_territory_q0.01"]
# M2b is left out for ESC: at ~1.45 M fragments the 99th percentile is 3-4 fragments, a quantization artifact
ESC_M = ["M1_depth", "M3_tmm_peaks", "M4a_tmm_bins10k", "M4b_tmm_bins10k_peakfree",
         "M5_median_ratio_bins10k", "M6a_unmarked_far100", "M7_csif", "M8_bound_input_own_q0.01",
         "M8_bound_territory_q0.01", "M9a_invariant_heldout", "M9b_invariant_heldout"]
CLASSES = [("hox", "Hox"), ("ov_down", "DiffBind\ndown"), ("me3_only", "H3K27me3\ndomains"), ("quiet_genic", "quiet\ngenic"),
           ("quiet_inter", "quiet\nintergenic"), ("flank", "flank\n≤5 kb"), ("ub_other", "other ub\npeaks"),
           ("active", "active\nsites"), ("ov_up", "DiffBind\nup")]


def style(ax):
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)
    for s in ["left", "bottom"]:
        ax.spines[s].set_color(TEXT2)
    ax.tick_params(colors=TEXT2, labelcolor=TEXT, labelsize=7)
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.set_axisbelow(True)


def panel_a(ax, ad):
    order = [m for m in ADULT_M if m in ad.method.unique()]
    y = {m: i for i, m in enumerate(order)}
    offs = {"H2AK119ub": -0.22, "H3K27ac": 0.0, "H3K27me3": 0.22}
    for mark, d in ad.groupby("mark"):
        for m, dm in d.groupby("method"):
            if m not in y:
                continue
            yy = y[m] + offs[mark]
            ax.scatter(dm.S, np.full(len(dm), yy), s=9, facecolors="none", edgecolors=MARK_COL[mark], lw=0.8, zorder=3)
            ax.plot([dm.S.mean()] * 2, [yy - 0.09, yy + 0.09], color=MARK_COL[mark], lw=2.2, solid_capstyle="round", zorder=4)
    ax.axvline(0, color=TEXT2, lw=0.8)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([LABELS[m] for m in order], fontsize=6.5)
    ax.invert_yaxis()
    ax.set_xlabel("S = log2 scale, mutant minus control, relative to depth", fontsize=7, color=TEXT)
    for mark, c in MARK_COL.items():
        ax.scatter([], [], s=12, facecolors="none", edgecolors=c, label=f"{mark} (dates)")
    ax.legend(fontsize=6, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=3)
    ax.set_title("A  Adult cerebellum: genotype offset per method\n(open = collection date; bar = mean)", fontsize=8, loc="left", color=TEXT)


def panel_b(ax, eb):
    order = ESC_M
    y = {m: i for i, m in enumerate(order)}
    offs = {"H2AK119ub": -0.15, "H3K27me3": 0.15}
    for mark, d in eb.groupby("mark"):
        tr = d[d.method == "a_true"]
        for _, r in tr.iterrows():
            ax.axvline(r.S, color=MARK_COL[mark], lw=1.0, ls="--", zorder=1)
        for m, dm in d.groupby("method"):
            if m not in y:
                continue
            ax.scatter(dm.S, np.full(len(dm), y[m] + offs[mark]), s=14, color=MARK_COL[mark], zorder=3,
                       edgecolors="white", lw=0.5)
    ax.axvline(0, color=TEXT2, lw=0.8)
    ax.set_yticks(range(len(order)))
    lab = {m: LABELS[m] for m in order}
    lab["M9a_invariant_heldout"] = "Invariant set, control-stable (not held out in ESC)"
    lab["M9b_invariant_heldout"] = "Invariant set, genotype-stable (held out by pair)"
    ax.set_yticklabels([lab[m] for m in order], fontsize=6.5)
    ax.invert_yaxis()
    ax.set_xlabel("S, KO minus WT (log2); dashed = fly ChIP-Rx value per pair", fontsize=7, color=TEXT)
    ax.text(1.5, -0.9, "H2AK119ub\ncalibrated", color=MARK_COL["H2AK119ub"], fontsize=6, ha="center")
    ax.text(0.30, -0.9, "H3K27me3\ncalibrated", color=MARK_COL["H3K27me3"], fontsize=6, ha="center")
    ax.set_ylim(len(order) - 0.4, -1.4)
    ax.set_title("B  ESC Bap1-KO benchmark (2 pairs per mark)", fontsize=8, loc="left", color=TEXT)


def panel_c(ax, ce):
    order = [m for m in ADULT_M if m in ce.method.unique()]
    sub = ce.set_index("method").loc[order]
    M = sub[[c for c, _ in CLASSES]].to_numpy()
    cmap = LinearSegmentedColormap.from_list("div", ["#1f5fae", "#8fb8ea", "#efefef", "#f2a3a3", "#c9302c"])
    im = ax.imshow(M, cmap=cmap, vmin=-1.2, vmax=1.2, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M[i, j]
            ax.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=5.2,
                    color="white" if abs(v) > 0.8 else TEXT)
    ax.set_xticks(range(len(CLASSES)))
    ax.set_xticklabels([l for _, l in CLASSES], fontsize=5.5)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([LABELS[m] for m in order], fontsize=6.5)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    cb = plt.colorbar(im, ax=ax, fraction=0.03, pad=0.01)
    cb.ax.tick_params(labelsize=6)
    cb.set_label("log2 mutant/control", fontsize=6)
    ax.set_title("C  Adult H2AK119ub class effects under each scale (mean of 4 dates)", fontsize=8, loc="left", color=TEXT)


def panel_d(ax, sw, pc, ad):
    s = sw[(sw.system == "adult") & (sw.mark == "H2AK119ub")]
    ax.plot(s.S, s.up, color="#c9302c", lw=2, label="up (FDR < 0.05)")
    ax.plot(s.S, s.down, color="#1f5fae", lw=2, label="down (FDR < 0.05)")
    means = ad[(ad.mark == "H2AK119ub")].groupby("method").S.mean()
    pcs = pc[(pc.system == "adult") & (pc.mark == "H2AK119ub") & (pc.design == "genotype")].set_index("method")
    show = ["M2a_lab_tracks", "M3_tmm_peaks", "M1_depth", "M5_median_ratio_bins10k", "M6a_unmarked_far100",
            "M8_bound_IgG1_q0.01"]
    short = {"M2a_lab_tracks": "lab", "M3_tmm_peaks": "TMM peaks", "M1_depth": "depth", "M5_median_ratio_bins10k": "median ratio",
             "M6a_unmarked_far100": "far unmarked", "M8_bound_IgG1_q0.01": "IgG bound"}
    ymax = max(s.up.max(), s.down.max())
    for k, m in enumerate(show):
        if m not in means.index:
            continue
        x = means[m]
        ax.axvline(x, color=TEXT2, lw=0.6, ls=":")
        ax.text(x, ymax * (1.02 + 0.07 * (k % 2)), short[m], rotation=0, fontsize=5.8, ha="center", color=TEXT)
        if m in pcs.index:
            ax.scatter([x, x], [pcs.loc[m, "up"], pcs.loc[m, "down"]], s=10, color=TEXT, zorder=5)
    ax.set_xlabel("uniform offset S applied to mutant libraries (log2, relative to depth)", fontsize=7, color=TEXT)
    ax.set_ylabel(f"peaks called (of {int(s.n_tested.iloc[0]):,})", fontsize=7, color=TEXT)
    ax.set_ylim(0, ymax * 1.18)
    ax.legend(fontsize=6, frameon=False, loc="center left")
    ax.set_title("D  Adult H2AK119ub edgeR calls vs offset (dots: each method's own factors)", fontsize=8, loc="left", color=TEXT)


def main():
    ad = pd.read_csv(RES / "adult_offsets_by_date.tsv", sep="\t", dtype={"unit": str})
    eb = pd.read_csv(RES / "esc_benchmark.tsv", sep="\t")
    ce = pd.read_csv(RES / "class_effects_summary.tsv", sep="\t")
    ce = ce[(ce.system == "adult") & (ce.mark == "H2AK119ub")]
    # E. coli row for panel C: share effects plus the E. coli offset
    ecS = ad[(ad.mark == "H2AK119ub") & (ad.method == "M0_ecoli_carryover")].S.mean()
    base = ce[ce.method == "M1_depth"].copy()
    num = [c for c in base.columns if c not in ("system", "mark", "method")]
    base[num] = base[num] + ecS
    base["method"] = "M0_ecoli_carryover"
    ce = pd.concat([ce, base])
    sw = pd.concat([pd.read_csv(RES / f"peak_calls_offset_sweep_{m}.tsv", sep="\t") for m in ["H2AK119ub", "H3K27ac", "H3K27me3"]])
    pc = pd.concat([pd.read_csv(RES / f"peak_calls_{m}.tsv", sep="\t") for m in ["H2AK119ub", "H3K27ac", "H3K27me3"]])
    fig = plt.figure(figsize=(13, 10.5), facecolor="white")
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 1], height_ratios=[1, 1], wspace=0.55, hspace=0.32)
    a = fig.add_subplot(gs[0, 0]); style(a); panel_a(a, ad)
    b = fig.add_subplot(gs[0, 1]); style(b); panel_b(b, eb)
    c = fig.add_subplot(gs[1, 0]); panel_c(c, ce)
    d = fig.add_subplot(gs[1, 1]); style(d); d.grid(axis="y", color=GRID, lw=0.6); panel_d(d, sw, pc, ad)
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / "norm_compare.pdf", bbox_inches="tight")
    fig.savefig(FIG / "norm_compare.png", dpi=200, bbox_inches="tight")
    print("written", FIG / "norm_compare.pdf")


if __name__ == "__main__":
    main()
