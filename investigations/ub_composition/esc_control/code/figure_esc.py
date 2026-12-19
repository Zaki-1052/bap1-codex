# research/investigations/ub_composition/esc_control/code/figure_esc.py
"""Figure: uncalibrated share versus spike-calibrated changes in Bap1-KO ESCs, and the cerebellar shares.

Reads results/pair_effects.tsv, results/contrasts.tsv and results/cerebellum_date_effects_used.tsv.
Primary configuration: all retained fragments, 'esc' mask (gaps, N and ENCODE blacklist v2).
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
RES, FIG = HERE / "results", HERE / "figures"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"   # validated default categorical slots 1-3
INK, INK2, GRID = "#1f1f1f", "#6b6b6b", "#e4e4e4"
ORDER = ["me3_only", "ub_other", "flank", "active", "quiet_genic", "quiet_inter"]
NAMES = {"me3_only": "Polycomb domains\n(H3K27me3 only)", "ub_other": "Other H2AK119ub peaks",
         "flank": "Flanks (<=5 kb)", "active": "Active sites (H3K27ac)", "quiet_genic": "Quiet genic",
         "quiet_inter": "Quiet intergenic"}
MARKERS = {"rep1": "o", "rep2": "s"}


def style(ax, title):
    ax.set_title(title, loc="left", fontsize=9.5, color=INK, pad=6)
    ax.axvline(0, color=INK2, lw=0.8, zorder=1)
    ax.grid(axis="x", color=GRID, lw=0.6, zorder=0)
    for s in ["top", "right", "left"]:
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8, length=0)
    ax.set_yticks(range(len(ORDER)))
    ax.set_ylim(len(ORDER) - 0.5, -0.6)


def esc_panel(ax, p, mark, title):
    sub = p[(p.mark == mark) & (p["mode"] == "all") & (p["mask"] == "esc")]
    for col, color, dy, lab in [("log2_share", BLUE, -0.14, "Share of library (no spike)"),
                                ("log2_rx", ORANGE, 0.14, "Spike-calibrated (ChIP-Rx)")]:
        for pair, mk in MARKERS.items():
            v = sub[sub.pair == pair].set_index("group")[col].reindex(ORDER)
            ax.scatter(v.values, np.arange(len(ORDER)) + dy, s=30, marker=mk, color=color,
                       edgecolor="white", linewidth=1.2, zorder=3,
                       label=f"{lab}, {pair}" if True else None)
        m = sub.groupby("group")[col].mean().reindex(ORDER)
        ax.scatter(m.values, np.arange(len(ORDER)) + dy, s=90, marker="|", color=color, linewidth=2, zorder=2)
    style(ax, title)
    ax.set_yticklabels([NAMES[g] for g in ORDER], fontsize=8, color=INK)
    ax.set_xlabel("log2 Bap1-KO / WT", fontsize=8, color=INK2)


def cereb_panel(ax, p, c):
    sub = p[(p.mark == "ub") & (p["mode"] == "all") & (p["mask"] == "esc")]
    for pair, mk in MARKERS.items():
        v = sub[sub.pair == pair].set_index("group").log2_share.reindex(ORDER)
        ax.scatter(v.values, np.arange(len(ORDER)) - 0.14, s=30, marker=mk, color=BLUE, edgecolor="white",
                   linewidth=1.2, zorder=3)
    ax.scatter(sub.groupby("group").log2_share.mean().reindex(ORDER).values, np.arange(len(ORDER)) - 0.14,
               s=90, marker="|", color=BLUE, linewidth=2, zorder=2)
    for _, r in c.iterrows():
        ax.scatter(r[ORDER].astype(float).values, np.arange(len(ORDER)) + 0.14, s=22, marker="D", color=AQUA,
                   edgecolor="white", linewidth=1.0, zorder=3)
    ax.scatter(c[ORDER].astype(float).mean().values, np.arange(len(ORDER)) + 0.14, s=90, marker="|", color=AQUA,
               linewidth=2, zorder=2)
    style(ax, "C  H2AK119ub share: ESC ChIP vs adult cerebellum CUT&RUN")
    ax.set_yticklabels([NAMES[g] for g in ORDER], fontsize=8, color=INK)
    ax.set_xlabel("log2 mutant / control share of library", fontsize=8, color=INK2)
    ax.text(0.99, 0.98, "blue: ESC, 2 submission pairs\naqua: cerebellum, 4 collection dates",
            transform=ax.transAxes, ha="right", va="top", fontsize=7, color=INK2)


def contrast_panel(ax, jk, c):
    rows = [("ESC H2AK119ub", "ub"), ("ESC H3K27me3", "tri"), ("ESC H3K36me2", "di")]
    k = jk[(jk.contrast == "me3_only-quiet") & (jk["mode"] == "all") & (jk["mask"] == "esc")]
    ylab = []
    for i, (name, mark) in enumerate(rows):
        v = k[k.mark == mark]
        for _, r in v.iterrows():
            ax.plot([r.chrom_min, r.chrom_max], [i, i], color=BLUE, lw=2, alpha=0.4, zorder=2)
            ax.scatter(r.estimate, i, s=30, marker=MARKERS[r.pair], color=BLUE, edgecolor="white", linewidth=1.2, zorder=3)
        ylab.append(name)
    inp = pd.read_csv(RES / "pair_effects.tsv", sep="\t")
    inp = inp[(inp.mark == "input") & (inp["mode"] == "all") & (inp["mask"] == "esc")].set_index("group").log2_share
    i = len(rows)
    ax.scatter(inp["me3_only"] - inp["quiet"], i, s=30, marker="o", color=INK2, edgecolor="white", zorder=3)
    ylab.append("ESC input (one pair)")
    i += 1
    vals = c["me3_only-quiet"].astype(float)
    ax.scatter(vals, [i] * len(vals), s=22, marker="D", color=AQUA, edgecolor="white", linewidth=1.0, zorder=3)
    ax.scatter(vals.mean(), i, s=90, marker="|", color=AQUA, linewidth=2, zorder=2)
    ylab.append("Cerebellum H2AK119ub\n(4 dates)")
    ax.set_yticks(range(len(ylab)))
    ax.set_yticklabels(ylab, fontsize=8, color=INK)
    ax.set_ylim(len(ylab) - 0.5, -0.6)
    ax.axvline(0, color=INK2, lw=0.8, zorder=1)
    ax.grid(axis="x", color=GRID, lw=0.6, zorder=0)
    for s in ["top", "right", "left"]:
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8, length=0)
    ax.set_title("D  Scale-free contrast: domains minus quiet chromatin", loc="left", fontsize=9.5, color=INK, pad=6)
    ax.set_xlabel("log2 KO/WT (domain share) - log2 KO/WT (quiet share)", fontsize=8, color=INK2)
    ax.text(0.99, 0.98, "identical with or without spike-in;\nbars: delete-one-chromosome range",
            transform=ax.transAxes, ha="right", va="top", fontsize=7, color=INK2)


def main():
    p = pd.read_csv(RES / "pair_effects.tsv", sep="\t")
    jk = pd.read_csv(RES / "contrasts.tsv", sep="\t")
    c = pd.read_csv(RES / "cerebellum_date_effects_used.tsv", sep="\t", dtype={"date": str})
    fig, axes = plt.subplots(2, 2, figsize=(11, 8.2), constrained_layout=True)
    esc_panel(axes[0, 0], p, "ub", "A  ESC H2AK119ub: share vs spike-calibrated")
    esc_panel(axes[0, 1], p, "tri", "B  ESC H3K27me3: share vs spike-calibrated")
    cereb_panel(axes[1, 0], p, c)
    contrast_panel(axes[1, 1], jk, c)
    handles = [plt.Line2D([], [], ls="", marker="o", color=BLUE, label="ESC share of library (no spike), rep1"),
               plt.Line2D([], [], ls="", marker="s", color=BLUE, label="ESC share, rep2"),
               plt.Line2D([], [], ls="", marker="o", color=ORANGE, label="ESC spike-calibrated, rep1"),
               plt.Line2D([], [], ls="", marker="s", color=ORANGE, label="ESC spike-calibrated, rep2"),
               plt.Line2D([], [], ls="", marker="D", color=AQUA, label="Cerebellum share, per collection date"),
               plt.Line2D([], [], ls="", marker="|", color=INK2, markersize=10, mew=2, label="mean")]
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=8, frameon=False, bbox_to_anchor=(0.5, -0.06))
    fig.suptitle("Bap1-KO ESC positive control (Conway et al. 2021, sampled reads) for the cerebellar H2AK119ub share test",
                 fontsize=10.5, color=INK, x=0.01, ha="left")
    FIG.mkdir(exist_ok=True)
    for ext in ["pdf", "png"]:
        fig.savefig(FIG / f"esc_positive_control.{ext}", dpi=170, bbox_inches="tight")


if __name__ == "__main__":
    main()
