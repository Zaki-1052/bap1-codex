#!/usr/bin/env python
# research/investigations/rna/plot_core.py
"""Plot candidate RNA estimates and locus-specific evidence for Bap1 deletion."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

p = argparse.ArgumentParser()
p.add_argument("tables", type=Path)
p.add_argument("figures", type=Path)
a = p.parse_args()
a.figures.mkdir(exist_ok=True, parents=True)

def save(fig, name):
    fig.savefig(a.figures / f"{name}.pdf")
    fig.savefig(a.figures / f"{name}.png", dpi=220)
    plt.close(fig)

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
lab = pd.read_table(a.tables / "workbook_candidates.tsv")
te = pd.read_table(a.tables / "adult_te_candidates.tsv")
te_adjusted = pd.read_table(a.tables / "adult_te_age_sex_adjusted_candidates.tsv")
genes = ["Tet1","Tet2","Tet3","Dnmt1","Dnmt3a","Dnmt3b","Bap1","Mecp2",
         "Slc23a1","Slc23a2","Slc2a1","Slc2a3"]
source_specs = [
    ("Adult workbook", "#21618c", lab[lab.contrast == "adult"]),
    ("Adult TE gene counts", "#169a84", te),
    ("Adult TE age/sex adjusted", "#6d9d47", te_adjusted),
    ("Early tads workbook", "#cd654c", lab[lab.contrast == "p12_tads"]),
    ("Early modality workbook", "#a14c99", lab[lab.contrast == "p12_early_modality"]),
]
fig, ax = plt.subplots(figsize=(8.2, 7.0))
fig.subplots_adjust(left=.17,right=.97,bottom=.23,top=.94)
ax.axvline(0, color="#7a7a7a", lw=.8)
for i, (label, color, df) in enumerate(source_specs):
    x = df[df.gene_symbol.isin(genes)].set_index("gene_symbol").reindex(genes)
    y = np.arange(len(genes)) + (i-2)*.13
    valid = x.log2FoldChange.notna()
    values = x.log2FoldChange[valid]
    err = x.lfcSE[valid] * 1.95996398454
    ax.errorbar(values, y[valid], xerr=err, fmt="o", color=color, label=label,
                markersize=3.8, ecolor=color, lw=1.1, capsize=2)
    significant = valid & (x.padj < .05)
    ax.scatter(x.log2FoldChange[significant], y[significant], marker="o",
               s=42, facecolor="none", edgecolor=color, linewidth=.8)
for i in range(len(genes)):
    if i % 2 == 0:
        ax.axhspan(i-.49, i+.49, color="#e7edf1", alpha=.45, zorder=-1)
ax.set_yticks(np.arange(len(genes)), labels=[g+"†" if g=="Slc23a1" else g for g in genes])
ax.invert_yaxis()
ax.set_xlabel("log₂(mutant / control), estimate with unadjusted 95% Wald CI")
ax.set_title("Nuclear RNA abundance at methylation-related genes", loc="left", fontweight="bold")
ax.legend(loc="upper center", bbox_to_anchor=(.5,-.12), ncol=2, frameon=False)
fig.text(.17,.018,"Outer rings indicate genome-wide BH q < 0.05. Missing entries omitted. † Adult Slc23a1 counts are mostly antisense.",fontsize=7.3)
save(fig,"candidate_genotype_forest")

e = pd.read_table(a.tables / "bap1_exon_coverage.tsv")
s = pd.read_table(a.tables / "bap1_deletion_per_library.tsv")
fig, axs = plt.subplots(1,3,figsize=(10.3,3.8),gridspec_kw={"width_ratios":[2.35,1,1]})
fig.subplots_adjust(left=.075,right=.985,bottom=.20,top=.86,wspace=.43)
colors={"ctrl":"#21618c","mut":"#be4d39"}
for cond in ("ctrl","mut"):
    subset=e[e.condition==cond]
    aggregate=[]
    for sample, x in subset.groupby("sample"):
        x=x.sort_values("exon")
        depth=s.loc[s["sample"]==sample,"other_exons_depth"].item()
        values=x.per_base_depth/depth
        axs[0].plot(x.exon,values,color=colors[cond],alpha=.24,lw=.8)
        aggregate.append(values.to_numpy())
    axs[0].plot(x.exon,np.mean(aggregate,axis=0),color=colors[cond],lw=2,
                label="Control" if cond=="ctrl" else "Mutant")
    sub=s[s.condition==cond].sort_values("sample")
    xpos=0 if cond=="ctrl" else 1
    jitter=np.linspace(-.13,.13,len(sub))
    axs[1].scatter(xpos+jitter,sub.floxed_vs_other_depth,color=colors[cond],s=24)
    axs[1].hlines(sub.floxed_vs_other_depth.mean(),xpos-.18,xpos+.18,color=colors[cond],lw=1.4)
    axs[2].scatter(xpos+jitter,sub.junction_5_to_13_distinct_BAM_fragments,color=colors[cond],s=24)
axs[0].axvspan(5.5,12.5,color="#d4d4d4",alpha=.35,zorder=-1,label="Floxed exons")
axs[0].set_xticks(list(range(1,18,2)))
axs[0].set_xlabel("Exon number (Bap1-001)")
axs[0].set_ylabel("Exon depth / other exons' depth")
axs[0].legend(frameon=False,loc="upper right",fontsize=8)
axs[1].set_ylabel("Exons 6–12 / other exons depth")
axs[2].set_ylabel("Fragments at exon 5→13 junction")
axs[2].yaxis.set_major_locator(MaxNLocator(integer=True))
for ax in axs[1:]:
    ax.set_xticks([0,1],labels=["Ctrl","Mut"])
    ax.set_xlim(-.35,1.35)
    ax.set_ylim(bottom=-0.04 if ax is axs[1] else -0.45)
fig.suptitle("Bap1 exons 6–12 are depleted in mutant adult nuclear RNA (7 + 7 libraries)",fontweight="bold")
save(fig,"bap1_deletion_rna")
