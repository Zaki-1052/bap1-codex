# research/investigations/ub_composition/other_assays/code/figure.py
"""Pair-level mutant/control log2 share ratios per class, one panel per assay (static PDF/PNG).

Top row: raw log2(share_mut / share_ctrl) per numbered control/mutant pair (dots) and the mean (bar).
Bottom row: signal-to-noise diagnostic log2(R_c / R_quiet) for enriched classes (snr_diagnostic.py).
A class whose control enrichment over territory is below 1.5 in any pair is not read; it is
drawn as a hollow grey marker without a mean bar. Inputs: results/pair_table.tsv (key_numbers.py,
which already includes the adult H2AK119ub reference recomputed read-only) and results/snr_diagnostic.tsv.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
TOP = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "ov_up", "ov_down", "hox"]
TOP_LAB = ["quiet\nintergenic", "quiet\ngenic", "flank\n≤5 kb", "other ub\npeaks", "active", "bivalent",
           "H3K27me3\nonly", "ub-up\noverlay", "ub-down\noverlay", "Hox\nclusters"]
BOT = ["ub_other", "active", "bivalent", "me3_only", "ov_up", "ov_down", "hox"]
BOT_LAB = TOP_LAB[3:]
PANELS = [("H2AK119ub_adult_reference", "Adult H2AK119ub (primary's run)\n6 pairs, 4 dates"),
          ("H2AK119ub_P12", "P12 H2AK119ub\n4 pairs, 2 dates"),
          ("RING1B_adult", "Adult RING1B (crosslinked)\n3 pairs 260810; 260430 open"),
          ("H3K27me3_adult", "Adult H3K27me3\n4 pairs, 3 dates"),
          ("H3K27me3_P12", "P12 H3K27me3\n4 pairs, 2 dates")]
BLUE, INK, GREY = "#257de0", "#191919", "#666666"


def dots(ax, xk, v, stable=True, sens=None):
    """sens marks sensitivity-only pairs (open markers, excluded from the mean bar)."""
    sens = np.zeros(v.size, bool) if sens is None else np.asarray(sens, bool)
    ok = np.isfinite(v)
    v, sens = v[ok], sens[ok]
    xs = np.full(v.size, xk) + (np.linspace(-0.13, 0.13, v.size) if v.size > 1 else 0)
    if stable:
        ax.scatter(xs[~sens], v[~sens], s=24, color=BLUE, edgecolor="white", linewidth=0.8, zorder=3)
        ax.scatter(xs[sens], v[sens], s=24, facecolor="white", edgecolor=BLUE, linewidth=1.0, zorder=3)
        if (~sens).any():
            ax.plot([xk - 0.3, xk + 0.3], [v[~sens].mean()] * 2, color=INK, lw=2, zorder=4)
    else:
        ax.scatter(xs, v, s=14, facecolor="none", edgecolor=GREY, linewidth=0.8, zorder=3)


def main():
    E = pd.read_csv(HERE / "results/pair_table.tsv", sep="\t")
    E = E[E.route == "pairs"]
    D = pd.read_csv(HERE / "results/snr_diagnostic.tsv", sep="\t")
    D = D[D.unit_type == "pair"].copy()
    D["assay"] = D.assay.str.split("|").str[0]
    panels = [p for p in PANELS if p[0] in set(E.assay)]
    fig, axes = plt.subplots(2, len(panels), figsize=(3.2 * len(panels), 7.6), squeeze=False,
                             gridspec_kw=dict(height_ratios=[1, 1]))
    for j, (key, title) in enumerate(panels):
        sub = E[E.assay == key]
        # PI instruction (memory/pi_notes.md): RING1B is reported on the three 260810 pairs; the 260430
        # pair is shown as an open marker and excluded from the mean bar.
        sens = sub.unit.astype(str).str.startswith("260430").to_numpy() if key == "RING1B_adult" else None
        ax = axes[0, j]
        ax.axhline(0, color=GREY, lw=0.8, zorder=0)
        for k, c in enumerate(TOP):
            dots(ax, k, sub[c].to_numpy(float), sens=sens)
        ax.set_xticks(range(len(TOP)))
        ax.set_xticklabels(TOP_LAB, fontsize=6.5, rotation=90)
        ax.axvline(6.5, color=GREY, lw=0.5, ls=":")
        ax.set_title(title, fontsize=9)
        ax.set_ylim(-1.35, 1.15)
        ax.set_xlim(-0.6, len(TOP) - 0.4)
        ax = axes[1, j]
        ax.axhline(0, color=GREY, lw=0.8, zorder=0)
        dsub = D[D.assay == key]
        for k, c in enumerate(BOT):
            stable = True
            if c != "hox":
                flag = dsub[f"unstable_{c}"].astype(str).str.lower().eq("true")
                stable = not flag.any()
            dots(ax, k, sub[f"adj_{c}"].to_numpy(float), stable, sens=sens)
        ax.set_xticks(range(len(BOT)))
        ax.set_xticklabels(BOT_LAB, fontsize=6.5, rotation=90)
        ax.axvline(3.5, color=GREY, lw=0.5, ls=":")
        ax.set_ylim(-1.5, 1.8)
        ax.set_xlim(-0.6, len(BOT) - 0.4)
        for a in axes[:, j]:
            for sp in ["top", "right"]:
                a.spines[sp].set_visible(False)
            a.tick_params(axis="y", labelsize=8)
            if j > 0:
                a.set_yticklabels([])
    axes[0, 0].set_ylabel("log2 (mutant share / control share)", fontsize=8)
    axes[1, 0].set_ylabel("log2 (R_class / R_quiet)\nchange beyond a uniform\nsignal-to-noise scaling", fontsize=8)
    fig.suptitle("Unique MAPQ≥30 autosomal fragments in adult-control-defined classes. Dots: numbered control/"
                 "mutant pairs (RING1B: open = 260430 pair, not in the mean). Bars: mean.\nBottom row: hollow grey = pair of a class below 1.5x territory in another pair; empty = not read in any pair.",
                 fontsize=8.5)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    out = HERE / "figures/class_shares"
    fig.savefig(str(out) + ".pdf")
    fig.savefig(str(out) + ".png", dpi=200)
    print("wrote", out)


if __name__ == "__main__":
    main()
