# research/reviews/opus_audit/meth_result5/code/figure.py
"""Summary figure for the meth_result5 audit (static, light mode).
A: gene-body 5mC/5hmC change, all tested genes vs significant genes only.
B: per-state rates with all tested units as denominator, gene body vs promoter.
C: MeCP2-GST Down / Up rate by decile of control H3K27me3 signal at the peak.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import OUT, RES, STATES

BLUE, ORANGE = "#257de0", "#f47230"
INK, INK2, GRID = "#1f1f1f", "#6b6b6b", "#e7e7e7"
plt.rcParams.update({"font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(1, 4, figsize=(14, 3.8), gridspec_kw={"width_ratios": [1, 1, 1.3, 1.2]})

for i, (mark, f) in enumerate((("5mC", "gene_mc_states_labconv.tsv"), ("5hmC", "gene_hmc_states_labconv.tsv"))):
    d = pd.read_csv(STATES / f, sep="\t")
    x = d.mod_difference * 100
    bins = np.arange(-10, 10.01, 0.25)
    a = ax[i]
    a.hist(x.clip(-10, 10), bins=bins, histtype="step", color=BLUE, lw=1.5,
           label=f"all tested (n={len(x):,}; mean {x.mean():+.2f})")
    xs = x[d.significant]
    a.hist(xs.clip(-10, 10), bins=bins, histtype="step", color=ORANGE, lw=1.5,
           label=f"q<0.05 only (n={len(xs):,}; mean {xs.mean():+.2f})")
    a.axvline(0, color=INK2, lw=0.6, ls="--")
    a.set_xlabel(f"Gene-body {mark}, mutant − control (pp; clipped at ±10)")
    a.set_ylabel("genes per 0.25 pp")
    a.set_title(f"A{i + 1}. {mark}: {100 * (x > 0).mean():.0f}% of all genes >0, "
                f"{100 * (xs > 0).mean():.0f}% of significant", fontsize=8, loc="left")
    a.legend(frameon=False, fontsize=6.5, loc="upper left")
    a.grid(axis="y", color=GRID, lw=0.5)

st = pd.read_csv(RES / "p2_state_tables_all_tested.tsv", sep="\t")
st = st[(st.mark == "5mC") & st.chromatin_state.isin(["Active_Promoter", "Repressed_Promoter"])
        & st.unit.str.startswith(("gene body", "promoter"))]
labels = [f"{'gene body' if u.startswith('gene') else 'promoter'}\n{s.split('_')[0]}\nn={n:,}"
          for u, s, n in zip(st.unit, st.chromatin_state, st.n_tested)]
xpos = np.arange(len(st))
a = ax[2]
a.bar(xpos - 0.2, st.pct_sig_up_of_tested, 0.38, color=BLUE, label="significant 5mC gain")
a.bar(xpos + 0.2, st.pct_sig_down_of_tested, 0.38, color=ORANGE, label="significant 5mC loss")
for xp, up, dn, lab in zip(xpos, st.pct_sig_up_of_tested, st.pct_sig_down_of_tested,
                           st["pct_up_among_sig (lab metric)"]):
    a.text(xp - 0.2, up + 1, f"{up:.1f}", ha="center", fontsize=6.5, color=INK)
    a.text(xp + 0.2, dn + 1, f"{dn:.1f}", ha="center", fontsize=6.5, color=INK)
a.set_xticks(xpos, labels, fontsize=6.5)
a.set_ylabel("% of all tested units")
a.set_title("B. 5mC calls by state, all-tested denominator", fontsize=8, loc="left")
a.legend(frameon=False, fontsize=6.5)
a.grid(axis="y", color=GRID, lw=0.5)

dec = pd.read_csv(RES / "p3b_gst_down_by_ctrl_k27me3_decile.tsv", sep="\t")
a = ax[3]
xd = np.arange(1, 11)
a.plot(xd, dec.pct_down, color=BLUE, lw=2, marker="o", ms=4, label="MeCP2-GST Down (FDR<0.05)")
a.plot(xd, dec.pct_up, color=ORANGE, lw=2, marker="o", ms=4, label="MeCP2-GST Up (FDR<0.05)")
a.set_xticks(xd)
a.set_xlabel("Control H3K27me3 decile at peak (1 = lowest)")
a.set_ylabel("% of 20,265 tested peaks per decile")
a.set_title("C. All 202,650 GST peaks by control H3K27me3", fontsize=8, loc="left")
a.legend(frameon=False, fontsize=6.5, loc="center right")
a.grid(axis="y", color=GRID, lw=0.5)
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(OUT / "results" / f"meth_result5_summary.{ext}", dpi=200)
print("saved figure")
