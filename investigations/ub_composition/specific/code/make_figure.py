# research/investigations/ub_composition/specific/code/make_figure.py
"""Figure: held-out sizing of H2AK119ub changes at control H3K27me3 domains (static PDF + PNG)."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

RES = Path("/data2/codex/research/investigations/ub_composition/specific/results")
FIG = Path("/data2/codex/research/investigations/ub_composition/specific/figures")
DOM, QUIET, SAME, NOISE = "#257de0", "#f47230", "#00b894", "#8c8c8c"  # validated slots 1-3 + neutral gray
TEXT, GRID = "#191919", "#e6e6e6"
DATES = ["2023-09-27", "2024-01-03", "2024-07-25", "2025-05-14"]

plt.rcParams.update({"font.size": 8, "axes.edgecolor": "#999999", "axes.labelcolor": TEXT, "xtick.color": TEXT,
                     "ytick.color": TEXT, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlesize": 9, "axes.titleweight": "bold", "legend.frameon": False})


def tails_panel(ax, s, ref, title):
    x = s[(s.universe == "me3") & (s.subset == "me3_all") & (s.tmin == 10) & (s["rank"] == "raw") & (s.ref == ref)]
    xs = {0.05: 0, 0.10: 1, 0.20: 2}
    for direction in ("loss", "gain"):
        d = x[x.direction == direction].sort_values("tail")
        pos = np.array([xs[round(t, 2)] for t in d["tail"]])
        ax.errorbar(pos - 0.12, d.held, yerr=[d.held - d.held_min, d.held_max - d.held], fmt="o", color=DOM, ms=5,
                    lw=1.2, capsize=0, label="H3K27me3 domains" if direction == "loss" else None)
        ax.plot(pos + 0.12, d.quiet_held, "s", color=QUIET, ms=5, label="quiet windows (T-matched)" if direction == "loss" else None)
        ax.plot(pos, d.binom_held, "x", color=NOISE, ms=5, label="counting noise (binomial)" if direction == "loss" else None)
    ax.axhline(0, color="#999999", lw=0.8)
    ax.set_xticks([0, 1, 2], ["5%", "10%", "20%"])
    ax.set_xlabel("tail selected on 2 dates (bottom = loss, top = gain)")
    ax.set_ylabel("held-out excess, log2 (other 2 dates)")
    ax.set_title(title, loc="left")
    ax.grid(axis="y", color=GRID, lw=0.6)
    ax.set_xlim(-0.5, 2.5)


def density_panel(ax, ref, title):
    # quiet windows touching any DiffBind consensus peak are removed (density_check.py)
    x = pd.read_csv(RES / f"density_strata_ubpeak_check_{ref}_summary.tsv", sep="\t")
    for name, col, lab, mk in (("peaks", DOM, "H3K27me3 domains", "o"),
                               ("primary_no_ub_peak", QUIET, "quiet windows, count-scaled (no ub peak)", "s"),
                               ("samewidth_no_ub_peak", SAME, "quiet windows, same width (no ub peak)", "^")):
        y = x[(x.set == name) & (x.n >= 20)].sort_values("decile")
        ax.errorbar(y.decile, y.held, yerr=[y.held - y.held_min, y.held_max - y.held], fmt=mk + "-", color=col, ms=4,
                    lw=1.5, capsize=0, label=lab)
    ax.axhline(0, color="#999999", lw=0.8)
    ax.set_xticks(range(10), [str(i + 1) for i in range(10)])
    ax.set_xlabel("decile of control density on selection dates\n(deciles of the domains; quiet windows rarely reach deciles 6-10)")
    ax.set_ylabel("held-out excess, log2")
    ax.set_title(title, loc="left")
    ax.grid(axis="y", color=GRID, lw=0.6)


def hox_panel(ax, h):
    h = h[h.region == "me3_peak_bins"]
    refs = [("excess_q01", "global quiet"), ("excess_local1000", "local ±1 Mb"), ("excess_local250", "local ±250 kb")]
    clusters = ["HoxA", "HoxB", "HoxC", "HoxD"]
    shades = [DOM, "#5fa0ea", "#a9cbf3"]
    for j, (col, lab) in enumerate(refs):
        for i, cl in enumerate(clusters):
            v = h[h.cluster == cl].set_index("date").loc[DATES, col].to_numpy()
            xx = i + (j - 1) * 0.25 + np.linspace(-0.06, 0.06, 4)
            ax.plot(xx, v, "o", color=shades[j], ms=4, label=lab if i == 0 else None)
    ax.axhline(0, color="#999999", lw=0.8)
    ax.set_xticks(range(4), clusters)
    ax.set_ylabel("excess, log2 (one dot per collection date)")
    ax.set_title("C  Hox clusters (K27me3 peak bins)", loc="left")
    ax.grid(axis="y", color=GRID, lw=0.6)
    ax.legend(loc="lower right", fontsize=7)


def maps_panel(ax, m, title):
    by = pd.read_csv(RES / "regional_maps_1mb_by_date.tsv.gz", sep="\t")
    by = by[(by.mark == "H2AK119ubLate") & (by.quiet_bp >= 200_000)]
    w = by.pivot_table(index=["chrom", "mb"], columns="date", values="lr")
    a, b = w[DATES[:2]].mean(1), w[DATES[2:]].mean(1)
    ax.scatter(a, b, s=3, color=DOM, alpha=0.35, linewidths=0)
    r = np.corrcoef(a, b)[0, 1]
    lim = [-1.6, 1.6]
    ax.plot(lim, lim, color="#999999", lw=0.8)
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel("H2AK119ub, dates 2023-09 + 2024-01")
    ax.set_ylabel("H2AK119ub, dates 2024-07 + 2025-05")
    mm = m.dropna(subset=["H2AK119ubLate", "H3K27me1Late", "H3K27acLate"])
    r1 = np.corrcoef(mm.H2AK119ubLate, mm.H3K27me1Late)[0, 1]
    r2 = np.corrcoef(mm.H2AK119ubLate, mm.H3K27acLate)[0, 1]
    ax.text(0.03, 0.97, f"r = {r:.2f}, {len(a)} 1 Mb bins\nvs H3K27me1 map r = {r1:.2f}\nvs H3K27ac map r = {r2:.2f}",
            transform=ax.transAxes, va="top", fontsize=7, color=TEXT)
    ax.set_title(title, loc="left")


def main():
    FIG.mkdir(exist_ok=True)
    s = pd.read_csv(RES / "summary" / "tails_summary.tsv", sep="\t")
    d = pd.read_csv(RES / "summary" / "density_summary.tsv", sep="\t")
    h = pd.read_csv(RES / "hox_by_date.tsv", sep="\t")
    m = pd.read_csv(RES / "regional_maps_1mb_mean.tsv.gz", sep="\t")
    fig, axs = plt.subplots(2, 3, figsize=(13, 8))
    tails_panel(axs[0, 0], s, "q01", "A  Held-out tails vs global quiet shift")
    tails_panel(axs[0, 1], s, "local250", "B  Held-out tails vs local quiet (±250 kb)")
    axs[0, 0].legend(loc="center left", bbox_to_anchor=(0.02, 0.64), fontsize=7)
    hox_panel(axs[0, 2], h)
    density_panel(axs[1, 0], "q01", "D  Excess by control density (global ref.)")
    axs[1, 0].legend(loc="lower right", fontsize=7)
    density_panel(axs[1, 1], "local250", "E  Excess by control density (local ±250 kb)")
    maps_panel(axs[1, 2], m, "F  Quiet chromatin, 1 Mb mut/ctrl map (log2)")
    fig.text(0.01, 0.005, "Adult H2AK119ub, 6 Bap1 mutant and 6 control libraries, 4 collection dates. Excess = log2 mutant/control "
             "share minus the reference shift of the same date.\nBars = range over the 6 two-vs-two date splits (splits share dates). "
             "Minimum T = 10; Math1-Cre regions and lab blacklist excluded. F: pairs of dates averaged; correlations with other marks use date means.", fontsize=7, color="#666666")
    fig.tight_layout(rect=(0, 0.035, 1, 1))
    fig.savefig(FIG / "specific_losses.pdf")
    fig.savefig(FIG / "specific_losses.png", dpi=160)


if __name__ == "__main__":
    main()
