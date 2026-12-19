# research/investigations/ub_composition/sensitivity/code/figures.py
"""Figures for the H2AK119ub composition sensitivity study. Reads ../results, writes ../figures (PDF + PNG).

Every panel shows per-date values (small dots, the experimental units) and their mean (larger mark).
Values are log2(mutant share / control share) within collection date.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent.parent
RES = HERE / "results"
FIG = HERE / "figures"
S1, S2, S3 = "#257de0", "#f47230", "#00b894"  # validated categorical slots 1-3 (light surface)
INK, INK2, GRID = "#191919", "#666666", "#d9d9d9"
D = ["in_peak", "0-0.5kb", "0.5-1kb", "1-2kb", "2-5kb", "5-10kb", "10-20kb", "20-50kb", "50-100kb", "100-200kb",
     "200-500kb", ">500kb"]
DL = ["in peak", "0–0.5", "0.5–1", "1–2", "2–5", "5–10", "10–20", "20–50", "50–100", "100–200", "200–500", ">500"]
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "font.family": "DejaVu Sans", "pdf.fonttype": 42})


def save(fig, name):
    fig.savefig(FIG / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(FIG / f"{name}.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def distance_profile():
    d = pd.read_csv(RES / "distance_date_effects.tsv", sep="\t")
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.8), sharey=True)
    series = [("all_readable", "All readable bins", S1, -0.12),
              ("quiet_only_no_diffbind", "Quiet bins only (>=5 kb from every control\npeak) outside all DiffBind H2AK119ub peaks", S2, 0.12)]
    for ax, gs, title in zip(axes, ["intergenic", "genic"], ["Outside vM25 gene spans", "Inside vM25 gene spans"]):
        ax.axhline(0, color=INK2, lw=0.8)
        for ex, lab, col, off in series:
            x = d[(d.gene_set == gs) & (d.exclusion == ex)]
            piv = x.pivot(index="distance", columns="date", values="log2_mut_ctrl").reindex(D)
            xs = np.arange(len(D)) + off
            for dt in piv.columns:
                ax.scatter(xs, piv[dt], s=9, color=col, alpha=0.45, lw=0, zorder=2)
            ax.plot(xs, piv.mean(axis=1), color=col, lw=2, marker="o", ms=4.5, mec="white", mew=1, zorder=3, label=lab)
        ax.set_xticks(range(len(D)), DL, rotation=45, ha="right", rotation_mode="anchor")
        ax.set_xlabel("Distance to nearest control H3K27ac peak (kb)")
        ax.set_title(title, color=INK, fontsize=10, loc="left")
        ax.grid(axis="y", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
    axes[0].set_ylabel("log2 mutant / control share\n(date-paired; dots = 4 dates)")
    axes[1].legend(frameon=False, fontsize=8, loc="upper right")
    axes[1].set_ylim(-0.45, 1.12)
    fig.suptitle("Adult H2AK119ub share change falls steadily with distance from control H3K27ac peaks "
                 "(intergenic: positive to ~20 kb, negative beyond ~50 kb)", x=0.01, ha="left", fontsize=10, color=INK)
    save(fig, "distance_profile")


def sensitivity_overview():
    f = pd.read_csv(RES / "filters_date_effects.tsv", sep="\t")
    fl = pd.read_csv(RES / "flank_date_effects.tsv", sep="\t")
    fu = pd.read_csv(RES / "fullmm10_date_effects.tsv", sep="\t")
    mt = pd.read_csv(RES / "matched_date_effects.tsv", sep="\t")
    rows = [
        ("Primary: MAPQ≥30, deduplicated, 5 kb flank", f[(f.setting == "q30_dedup") & (f.group == "me3_only_minus_quiet")]),
        ("(a) no duplicate collapsing", f[(f.setting == "q30_all") & (f.group == "me3_only_minus_quiet")]),
        ("(b) MAPQ≥1", f[(f.setting == "q1_dedup") & (f.group == "me3_only_minus_quiet")]),
        ("(b) MAPQ≥42", f[(f.setting == "q42_dedup") & (f.group == "me3_only_minus_quiet")]),
        ("(c) fragments <150 bp", f[(f.setting == "q30_dedup_lt150") & (f.group == "me3_only_minus_quiet")]),
        ("(c) fragments 150–300 bp", f[(f.setting == "q30_dedup_150to300") & (f.group == "me3_only_minus_quiet")]),
        ("(d) flank 2 kb", fl[(fl.setting == "flank_2000bp") & (fl.group == "me3_only_minus_quiet")]),
        ("(d) flank 20 kb", fl[(fl.setting == "flank_20000bp") & (fl.group == "me3_only_minus_quiet")]),
        ("(e) lab index, pairs 1, 2, 6", fu[(fu.setting == "lab_map__lab_labels") & (fu.group == "me3_only_minus_quiet")]),
        ("(e) full mm10, pairs 1, 2, 6", fu[(fu.setting == "full_map__full_labels") & (fu.group == "me3_only_minus_quiet")]),
    ]
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4), gridspec_kw={"width_ratios": [1, 1.05], "wspace": 0.6})
    ax.axvline(0, color=INK2, lw=0.8)
    for i, (lab, x) in enumerate(rows):
        y = len(rows) - 1 - i
        v = x.log2_mut_ctrl.to_numpy()
        ax.scatter(v, np.full(v.size, y), s=12, color=S1, alpha=0.5, lw=0, zorder=2)
        ax.scatter([v.mean()], [y], s=40, color=S1, edgecolor="white", lw=1, zorder=3)
        ax.text(0.205, y, f"{v.mean():+.3f}", va="center", ha="right", fontsize=8, color=INK)
    ax.set_yticks(range(len(rows)), [r[0] for r in rows][::-1])
    ax.set_xlim(-0.12, 0.21)
    ax.set_xlabel("me3_only minus quiet, log2 mutant/control share (date-paired)")
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.set_title("A. Unmatched me3_only − quiet under each setting\n"
                 "(small dots = dates; large dot and value = mean)", loc="left", fontsize=10, color=INK)
    # B. per distance class: me3_only and quiet separately
    far = D[5:]
    ax2.axhline(0, color=INK2, lw=0.8)
    for name, lab, col, off in [("by_distance_quiet", "quiet (>=5 kb from every control peak)", S1, -0.12),
                                ("by_distance_me3_only", "me3_only (control H3K27me3-only peaks)", S2, 0.12)]:
        piv = mt[mt.setting == name].pivot(index="group", columns="date", values="log2_mut_ctrl").reindex(far)
        xs = np.arange(len(far)) + off
        for dt in piv.columns:
            ax2.scatter(xs, piv[dt], s=9, color=col, alpha=0.45, lw=0, zorder=2)
        ax2.plot(xs, piv.mean(axis=1), color=col, lw=2, marker="o", ms=4.5, mec="white", mew=1, zorder=3, label=lab)
    ax2.set_xticks(range(len(far)), DL[5:], rotation=45, ha="right", rotation_mode="anchor")
    ax2.set_xlabel("Distance to nearest control H3K27ac peak (kb)")
    ax2.set_ylabel("log2 mutant / control share (date-paired)")
    ax2.grid(axis="y", color=GRID, lw=0.6)
    ax2.set_axisbelow(True)
    ax2.legend(frameon=False, fontsize=8, loc="upper center")
    ax2.set_ylim(-0.42, 0.32)
    ax2.set_title("B. By distance: quiet DNA falls steeply with distance;\n"
                  "me3_only is nearly flat until >500 kb (dots = dates)", loc="left", fontsize=10, color=INK)
    save(fig, "me3_minus_quiet_sensitivity")


def expression():
    e = pd.read_csv(RES / "expression_date_effects.tsv", sep="\t")
    m = pd.read_csv(RES / "matched_date_effects.tsv", sep="\t")
    cats = [("quiet_intergenic", None, "Intergenic"), ("quiet_genic_unmatched", "quiet_genic_unmatched_std", "No vM10\nmatch"),
            ("quiet_genic_filtered", "quiet_genic_filtered_std", "Not in RNA\nmodel"),
            ("quiet_genic_T1_low", "quiet_genic_T1_low_std", "Bottom\ntertile"),
            ("quiet_genic_T2_mid", "quiet_genic_T2_mid_std", "Middle\ntertile"),
            ("quiet_genic_T3_top", "quiet_genic_T3_top_std", "Top\ntertile")]
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    ax.axhline(0, color=INK2, lw=0.8)
    for j, (raw, std, lab) in enumerate(cats):
        for col, name, src, off, lbl in [(S1, raw, e[e.setting == "tierN"], -0.15, "Unadjusted"),
                                         (S2, std, m[m.setting == "expression_std_dac_tierN"], 0.15,
                                          "Standardised to the H3K27ac-distance mix of all quiet gene bodies")]:
            if name is None:
                continue
            v = src[src.group == name].log2_mut_ctrl.to_numpy()
            ax.scatter(np.full(v.size, j + off), v, s=12, color=col, alpha=0.5, lw=0, zorder=2)
            ax.scatter([j + off], [v.mean()], s=40, color=col, edgecolor="white", lw=1, zorder=3,
                       label=lbl if j == 1 else None)
    ax.set_xticks(range(len(cats)), [c[2] for c in cats])
    ax.set_ylabel("log2 mutant / control share\n(date-paired)")
    ax.set_xlabel("Quiet chromatin by adult control nuclear RNA of the overlapping gene (normalised counts)")
    ax.grid(axis="y", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.set_ylim(-0.48, 0.08)
    ax.legend(frameon=False, fontsize=8, loc="upper right", bbox_to_anchor=(1.0, 1.02))
    ax.set_title("Quiet gene bodies: silent genes lose the most H2AK119ub. Standardising for distance\n"
                 "to active elements shrinks the gradient among RNA-detected genes",
                 loc="left", fontsize=10, color=INK)
    save(fig, "expression_tiers")


if __name__ == "__main__":
    FIG.mkdir(exist_ok=True)
    distance_profile()
    sensitivity_overview()
    expression()
    print("done")
