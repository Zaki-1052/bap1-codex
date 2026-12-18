#!/usr/bin/env python
# research/investigations/rna/plot_cell_markers.py
"""Plot cell-identity marker signature estimates without implying cell fractions."""
import argparse
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

p=argparse.ArgumentParser()
p.add_argument("tables",type=Path)
p.add_argument("figures",type=Path)
a=p.parse_args()
x=pd.read_table(a.tables/"cell_marker_panel_sensitivity.tsv")
panels=["granule_mature","granule_lineage","granule_progenitor","cycling","purkinje",
        "inhibitory","interneuron","astrocyte","bergmann","oligodendrocyte","opc",
        "microglia","vascular","non_target_broad","non_target_minus_granule_lineage",
        "non_target_minus_granule_mature","ubc"]
sources=[("adult_te","metadata_adjusted","Adult TE counts, age/sex adjusted","#078c74"),
         ("adult","metadata_adjusted","Adult workbook, age/sex adjusted","#23659a"),
         ("p12_tads","unadjusted","Early TAD workbook","#c9674f"),
         ("p12_early_modality","unadjusted","Early alternate workbook","#9758a6")]
plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False})
fig,ax=plt.subplots(figsize=(8.6,7.7))
fig.subplots_adjust(left=.31,right=.975,bottom=.18,top=.94)
ax.axvline(0,color=".5",lw=.8)
for i,(src,model,label,color) in enumerate(sources):
    d=x[(x.source==src)&(x.model==model)].set_index("panel_or_gene").reindex(panels)
    y=np.arange(len(panels))+(i-1.5)*.15
    valid=d.log2_effect.notnull()
    est=d.log2_effect[valid]
    errs=np.array([est-d.ci95_low[valid],d.ci95_high[valid]-est])
    ax.errorbar(est,y[valid],xerr=errs,fmt="o",markersize=3.2,capsize=2,lw=1,
                color=color,label=label)
    significant=valid & (d.padj_panels<.05)
    ax.scatter(d.log2_effect[significant],y[significant],s=34,facecolor="none",edgecolor=color,lw=.8)
for i in range(len(panels)):
    if i%2==0:ax.axhspan(i-.49,i+.49,color="#e7edf1",alpha=.48,zorder=-1)
labels=[p.replace("_"," ").capitalize() for p in panels]
labels[-1]="Unipolar brush (Eomes only)"
ax.set_yticks(np.arange(len(panels)),labels=labels)
ax.invert_yaxis()
ax.set_xlabel("Mutant minus control marker score (log₂ scale; 95% CI)")
ax.set_title("Cell identity and maturation marker RNA",loc="left",fontweight="bold")
ax.legend(frameon=False,loc="upper center",bbox_to_anchor=(.5,-.08),ncol=2,fontsize=8)
fig.text(.31,.025,"Scores describe relative RNA marker abundance and can reflect either cell state or composition.\n"
         "Outer rings indicate marker-panel BH q < 0.05; see tables for included markers.",fontsize=8)
for suffix in ("png","pdf"):
    fig.savefig(a.figures/f"cell_marker_scores.{suffix}",dpi=220)
plt.close(fig)
