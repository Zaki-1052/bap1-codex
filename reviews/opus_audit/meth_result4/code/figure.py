# research/reviews/opus_audit/meth_result4/code/figure.py
"""Summary figure for the Result 4 audit (static PDF + PNG). Reads only results/*.tsv."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent.parent
RES, FIG = HERE / "results", HERE / "figures"
FIG.mkdir(exist_ok=True)
C1, C2, C3, C4 = "#257de0", "#f47230", "#00b894", "#6a4ce2"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False})
CTX = ["genes", "shores", "shelves", "promoters", "cgi", "tss"]
LAB = {"genes": "Gene bodies", "shores": "Shores", "shelves": "Shelves", "promoters": "Promoters", "cgi": "CGIs", "tss": "TSS"}
IDS = ['ctrl-F', 'ctrl-F-B2', 'ctrl-M', 'ctrl-M-B2', 'mut-F', 'mut-F-B2', 'mut-M', 'mut-M-B2']

s = pd.read_csv(RES / "context_summary.tsv", sep="\t").set_index("context").loc[CTX]
st = pd.read_csv(RES / "stratified_by_information.tsv", sep="\t")
pca = pd.read_csv(RES / "pca_checks.tsv", sep="\t")
rl = pd.read_csv(RES / "relabeling_35.tsv", sep="\t")

fig, ax = plt.subplots(2, 3, figsize=(10.5, 6.4))
# A, B: called fraction per context, 5mC and 5hmC
for k, m in enumerate(["mc", "hmc"]):
    a = ax[0, k]
    x = np.arange(len(CTX)); w = 0.26
    for j, (col, name, c) in enumerate([("lab_%s_pct_auto", "Lab binomial (modality)", C1),
                                         ("edgeR_%s_pct_auto", "Pool level, edgeR QL", C2),
                                         ("asin_%s_pct_auto", "Pool level, limma asin", C3)]):
        v = s[col % m].to_numpy()
        a.bar(x + (j - 1) * w, v, w - 0.02, color=c, label=name)
    a.set_xticks(x, [f"{LAB[c]}\n{s.loc[c, 'tested_auto']:,}" for c in CTX], fontsize=6.5, rotation=35, ha="right", rotation_mode="anchor")
    a.set_ylabel("Features called, q < .05 (%)")
    a.set_title(f"{'AB'[k]}. {'5mC' if m == 'mc' else '5hmC'}: called fraction, autosomes", loc="left", fontsize=8.5, color=INK)
    a.yaxis.grid(True, color=GRID); a.set_axisbelow(True)
    if k == 0:
        a.legend(frameon=False, fontsize=7, loc="upper right")
# C: call rate vs information decile (pool level, 5mC)
a = ax[0, 2]
d = st[st.mark.eq("mc")]
for c, col in [("genes", C1), ("shores", C2), ("shelves", C3), ("promoters", C4)]:
    z = d[d.context.eq(c) & (d.n >= 100)].sort_values("decile")
    a.plot(z.logN_median, z.pool_pct, "-o", color=col, lw=2, ms=4, label=LAB[c])
    a.text(z.logN_median.iloc[-1] + 0.04, z.pool_pct.iloc[-1], LAB[c], color=INK, fontsize=7, va="center")
a.set_xlabel("log10 total CpG calls per feature (decile median)")
a.set_ylabel("Called by edgeR QL, 5mC (%)")
a.set_title("C. Call rate at matched information", loc="left", fontsize=8.5, color=INK)
a.yaxis.grid(True, color=GRID); a.set_axisbelow(True); a.set_xlim(2.3, 5.0)
# D, E: lab PCA all chromosomes vs autosomes (5mC)
for k, sub in enumerate(["all (lab section 85)", "autosomes"]):
    a = ax[1, k]
    p = pca[(pca.mark == "mc") & (pca.subset == sub)].set_index("pc")
    sc = {pc: dict(x.split(":") for x in p.loc[pc, "scores"].split(";")) for pc in [1, 2]}
    for sid in IDS:
        col = C2 if "-F" in sid else C1
        mk = "o" if "ctrl" in sid else "^"
        a.scatter(float(sc[1][sid]), float(sc[2][sid]), s=46, color=col, marker=mk, edgecolor="white", linewidth=1.5, zorder=3)
        a.annotate(sid, (float(sc[1][sid]), float(sc[2][sid])), xytext=(4, 3), textcoords="offset points", fontsize=6, color=INK2)
    a.set_xlabel(f"PC1 ({p.loc[1, 'var_pct']:.1f}%), r with genotype {p.loc[1, 'r_G']:.2f}")
    a.set_ylabel(f"PC2 ({p.loc[2, 'var_pct']:.1f}%), r with sex {p.loc[2, 'r_S']:.2f}")
    t = "D. Section 85 5mC PCA as run (all chromosomes)" if k == 0 else "E. Same PCA, chrX and chrY removed"
    a.set_title(t, loc="left", fontsize=8.5, color=INK)
    a.axhline(0, color=GRID, lw=0.8, zorder=0); a.axvline(0, color=GRID, lw=0.8, zorder=0)
from matplotlib.lines import Line2D
ax[1, 0].legend(handles=[Line2D([], [], ls="", marker="o", color=C2, label="female"), Line2D([], [], ls="", marker="o", color=C1, label="male"),
                         Line2D([], [], ls="", marker="o", color=INK2, label="control"), Line2D([], [], ls="", marker="^", color=INK2, label="mutant")],
                frameon=False, fontsize=6.5, loc="lower center", ncol=2)
# F: exact relabeling, gene bodies 5mC, autosomes vs chrX
a = ax[1, 2]
for k, (cls, col, side) in enumerate([("auto", C1, 1), ("X", C2, 1)]):
    z = rl[(rl.context == "genes") & (rl.mark == "mc") & (rl.cls == cls) & (~rl.pool_offset_removed)].copy()
    z["rel"] = z.ms_pp2 / np.median(z.ms_pp2)
    z = z.sort_values("rel").reset_index(drop=True)
    xs = 1.6 * k + 0.12 * np.sin(np.arange(len(z)) * 2.1)
    a.scatter(xs, z.rel, s=14, color=col, alpha=0.6, edgecolor="none")
    for j, lab in enumerate(["G", "S", "B"]):
        i = int(np.flatnonzero(z.label.eq(lab))[0])
        a.scatter(xs[i], z.rel[i], s=40, facecolor="none", edgecolor=INK, linewidth=1.2, zorder=3)
        a.annotate({"G": "genotype", "S": "sex", "B": "batch"}[lab] + f", rank {int(z.rank_ms[i])}/35", (xs[i], z.rel[i]),
                   xytext=(side * 18, {"auto": {"G": 0, "S": -7, "B": 8}, "X": {"G": 10, "S": 0, "B": -10}}[cls][lab]), textcoords="offset points", fontsize=6.5, color=INK, va="center",
                   ha="right" if side < 0 else "left", arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6))
a.set_yscale("log"); a.set_xticks([0, 1.6], ["Autosomal genes\n(20,109)", "chrX genes\n(869)"], fontsize=7)
a.set_ylabel("Mean squared contrast / median over 35 splits")
a.set_title("F. All 35 balanced 4 v 4 relabelings, gene 5mC", loc="left", fontsize=8.5, color=INK)
a.yaxis.grid(True, color=GRID, which="major"); a.set_axisbelow(True); a.set_xlim(-0.4, 2.9)
fig.tight_layout()
fig.savefig(FIG / "result4_audit.pdf"); fig.savefig(FIG / "result4_audit.png", dpi=200)
print("saved")
