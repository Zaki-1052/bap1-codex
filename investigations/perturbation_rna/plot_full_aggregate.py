#!/usr/bin/env python
# research/investigations/perturbation_rna/plot_full_aggregate.py
"""Common-gene pooled RNA effect correlations and biological Bap1 signatures."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
FIG=HERE/"figures"
plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False,
                    "pdf.fonttype":42,"ps.fonttype":42})
STAGES={"adult":"Adult exon counts","adult_salmon":"Adult Salmon","p12":"P11/P12 Salmon"}
COLORS={"adult":"#285E83","adult_salmon":"#77A6C4","p12":"#B86616"}
PANELS=["brd4_exon","etv1_exon","top1_2b_exon"]
LABELS=["Brd4 (TRAP)","Etv1 (FANS)","Top1/2b (FANS)"]
MODEL="partial_plus_trap_development"


def main():
    raw=pd.read_table(OUT/"coverage_cross_assay_bap1_correlations.tsv")
    data=raw.loc[(raw.min_signal==1)&~raw.exclude_overlaps&~raw.long_only&raw.model.eq(MODEL)]
    scores=pd.read_table(OUT/"coverage_cross_assay_bap1_library_signatures.tsv")
    scores=scores.loc[scores.model.eq(MODEL)]
    fig,axes=plt.subplots(1,2,figsize=(11.2,5.0))
    shifts=[.22,0,-.22]
    y=np.arange(len(PANELS))[::-1]
    ax=axes[0]
    for (stage,label),shift in zip(STAGES.items(),shifts):
        frame=data.loc[data.stage.eq(stage)].set_index("panel")
        points=frame.loc[PANELS]
        ax.scatter(points.pearson,y+shift,c=COLORS[stage],s=33,label=label)
    ax.axvline(0,color="#888",ls="--",lw=.8)
    ax.set_yticks(y,labels=LABELS)
    ax.set_ylim(-.6,len(PANELS)-.4)
    ax.set_xlabel("Partial Pearson correlation with Bap1 RNA")
    ax.set_title("A   Pooled external RNA, common genes",loc="left",fontweight="bold")
    keys=PANELS+["brd4_exon_minus_etv1_exon"]
    labels=LABELS+["Brd4 minus Etv1"]
    y=np.arange(len(keys))[::-1]
    ax=axes[1]
    for (stage,label),shift in zip(STAGES.items(),shifts):
        points=scores.loc[scores.stage.eq(stage)].set_index("panel").loc[keys]
        x=points.mut_minus_ctrl.to_numpy()
        errors=np.vstack([x-points.ci_low,points.ci_high-x])
        ax.errorbar(x,y+shift,xerr=errors,fmt="o",ms=4,capsize=2.5,lw=1.1,color=COLORS[stage],label=label)
    ax.axvline(0,color="#888",ls="--",lw=.8)
    ax.set_yticks(y,labels=labels)
    ax.set_ylim(-.6,len(keys)-.4)
    ax.set_xlabel("Bap1 mutant − control (log₂ RNA score)")
    ax.set_title("B   Individual Bap1 library signatures",loc="left",fontweight="bold")
    handles,labels=axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,ncol=3,loc="lower center",bbox_to_anchor=(.5,.01),frameon=False)
    fig.subplots_adjust(wspace=.60,bottom=.24)
    fig.savefig(FIG/"unselected_aggregate_rna.png",dpi=220,bbox_inches="tight")
    fig.savefig(FIG/"unselected_aggregate_rna.pdf",bbox_inches="tight")
    plt.close(fig)


if __name__=="__main__":
    main()
