# research/investigations/ub_composition/other_assays/code/figure.py
"""Pair-level mutant/control log2 share ratios per class, one panel per assay (static PDF/PNG).

Top row: raw log2(share_mut / share_ctrl) per numbered pair (dots) and the mean (black tick).
Bottom row: the signal-to-noise diagnostic log2(R_c / R_quiet) from snr_diagnostic.py.
The adult H2AK119ub reference panel is recomputed, read-only, from the primary's library_shares.tsv.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
REF = Path("/data2/codex/research/investigations/ub_composition/results/library_shares.tsv")
CLASSES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "ov_up", "ov_down"]
LABELS = ["quiet\nintergenic", "quiet\ngenic", "flank\n≤5 kb", "other ub\npeaks", "active", "bivalent",
          "H3K27me3\nonly", "ub-up\noverlay", "ub-down\noverlay"]
PANELS = [("H2AK119ub_adult_reference|pairs", "Adult H2AK119ub (reference)\n6 pairs, 4 dates"),
          ("H2AK119ub_P12|pairs", "P12 H2AK119ub\n4 pairs, 2 dates"),
          ("RING1B_adult|pairs", "Adult RING1B (crosslinked)\n4 pairs, 2 prep dates"),
          ("H3K27me3_adult|pairs", "Adult H3K27me3\n4 pairs, 3 dates"),
          ("H3K27me3_P12|pairs", "P12 H3K27me3\n4 pairs, 2 dates")]
BLUE, INK, GREY = "#257de0", "#191919", "#666666"


def ref_pairs():
    s = pd.read_csv(REF, sep="\t", dtype={"date": str})
    s = s[s["mark"] == "H2AK119ubLate"].copy()
    s["pair"] = s.date + "_p" + s.public_name.str[-1]
    rows = []
    for p, sub in s.groupby("pair"):
        c, m = sub[sub.genotype == "ctrl"].iloc[0], sub[sub.genotype == "mut"].iloc[0]
        rows.append({"unit": p, **{k: np.log2(m[f"s_{k}"] / c[f"s_{k}"]) for k in CLASSES}})
    return pd.DataFrame(rows)


def main():
    E = pd.read_csv(HERE / "results/unit_effects.tsv", sep="\t")
    E = E[(E.unit_type == "pair") & (E.dedup == "unique") & (E.route == "pairs")]
    D = pd.read_csv(HERE / "results/snr_diagnostic.tsv", sep="\t")
    D = D[D.unit_type == "pair"]
    raw = {f"{a}|pairs": sub for a, sub in E.groupby("assay")}
    raw["H2AK119ub_adult_reference|pairs"] = ref_pairs()
    panels = [p for p in PANELS if p[0] in raw]
    fig, axes = plt.subplots(2, len(panels), figsize=(3.3 * len(panels), 7.2), sharey="row", squeeze=False)
    x = np.arange(len(CLASSES))
    for j, (key, title) in enumerate(panels):
        for i, (tab, cols, ylab) in enumerate([
                (raw[key], CLASSES, "log2 (mutant / control share)"),
                (D[D.assay == key], [f"adj_{c}" for c in CLASSES], "log2 (R_class / R_quiet)\nexcess-share scaling vs quiet")]):
            ax = axes[i, j]
            ax.axhline(0, color=GREY, lw=0.8, zorder=0)
            for k, c in enumerate(cols):
                v = tab[c].to_numpy(dtype=float)
                v = v[np.isfinite(v)]
                ax.scatter(np.full(v.size, x[k]) + np.linspace(-0.12, 0.12, v.size), v, s=22, color=BLUE,
                           edgecolor="white", linewidth=0.8, zorder=3)
                if v.size:
                    ax.plot([x[k] - 0.28, x[k] + 0.28], [v.mean()] * 2, color=INK, lw=2, zorder=4)
            if i == 1 and key.startswith("H3K27me3"):
                ax.text(x[4], ax.get_ylim()[0], "active: control\nnear territory,\nunstable", fontsize=6,
                        color=GREY, ha="center", va="bottom")
            ax.set_xticks(x)
            ax.set_xticklabels(LABELS if i == 1 else [""] * len(x), fontsize=7, rotation=90)
            ax.tick_params(axis="y", labelsize=8)
            for sp in ["top", "right"]:
                ax.spines[sp].set_visible(False)
            if j == 0:
                ax.set_ylabel(ylab, fontsize=8)
            if i == 0:
                ax.set_title(title, fontsize=9)
            ax.axvline(6.5, color=GREY, lw=0.5, ls=":")
    fig.suptitle("Share of unique MAPQ≥30 autosomal fragments in adult-control-defined classes; dots = numbered "
                 "control/mutant pairs, bar = mean", fontsize=9)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    out = HERE / "figures/class_shares"
    fig.savefig(str(out) + ".pdf")
    fig.savefig(str(out) + ".png", dpi=200)
    print("wrote", out)


if __name__ == "__main__":
    main()
