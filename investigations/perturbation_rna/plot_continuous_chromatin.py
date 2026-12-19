#!/usr/bin/env python
# research/investigations/perturbation_rna/plot_continuous_chromatin.py
"""Plot continuous external RNA associations and independent-baseline checks."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
FIG = HERE / "figures"
METRICS = {"ac":"H3K27ac", "PC1":"Compartment PC1", "enh":"Enhancer trans preference",
           "gene":"Gene trans preference", "enh_gene":"Enhancer / gene preference",
           "ub":"H2AK119ub", "exons":"RNA", "mc":"5mCG", "hmc":"5hmCG",
           "share":"5hmCG share", "total":"5mCG + 5hmCG"}
PALETTE = {"brd4": "#9B4D33", "etv1": "#275F81", "top1_2b": "#738B65"}
plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False,
                    "pdf.fonttype":42,"ps.fonttype":42})


def horizontal(ax, frame, value, low, high, y, color, label, shift=0):
    data = frame.set_index("outcome").loc[list(METRICS)]
    x = data[value].to_numpy()
    errors = np.vstack([x-data[low].to_numpy(), data[high].to_numpy()-x])
    ax.errorbar(x, y+shift, xerr=errors, fmt="o", color=color, ms=3, lw=1,
                capsize=2, label=label)


def association_plot():
    values = pd.read_table(OUT / "continuous_chromatin_correlations.tsv")
    splits = pd.read_table(OUT / "continuous_chromatin_split_summary.tsv")
    rows = np.arange(len(METRICS))[::-1]
    fig, axes = plt.subplots(1,3,figsize=(13.8,7.1),sharey=True)
    primary = values.query('population == "all" and feature == "exons" and age == "adult" and adjustment == "independent_context"')
    for (panel, color), shift, label in zip(PALETTE.items(), (.22,0,-.22), ("Brd4", "Etv1", "Top1/2b")):
        horizontal(axes[0],primary.loc[primary.external.eq(panel)],"pearson","lo","hi",rows,color,label,shift)
    axes[0].set_title("A  Adult, independent context",loc="left",fontweight="bold")
    axes[0].set_xlabel("Partial Pearson r")
    axes[0].legend(loc="lower left",bbox_to_anchor=(-.02,-.20),frameon=False,ncol=3,fontsize=9)
    contrasts = values.query('feature == "exons" and external == "brd4_minus_etv1"')
    for query, label, color, shift in [
        ('population=="all" and adjustment=="independent_context" and age=="early"',"Early, all 1,491","#44719E",.22),
        ('population=="all" and adjustment=="independent_context" and age=="adult"',"Adult, all 1,491","#A74D32",0),
        ('population=="outside_selected" and adjustment=="independent_context" and age=="adult"',"Adult, outside selected 1,133","#595959",-.22)]:
        horizontal(axes[1],contrasts.query(query),"pearson","lo","hi",rows,color,label,shift)
    axes[1].set_title("B  Brd4 minus Etv1",loc="left",fontweight="bold")
    axes[1].set_xlabel("Difference in partial r")
    axes[1].legend(loc="lower left",bbox_to_anchor=(-.02,-.23),frameon=False,fontsize=9)
    # This panel displays rotation ranges, not confidence intervals.
    splits = splits.query('feature == "exons" and external == "brd4_minus_etv1" and population == "all"')
    for label, adjustment, color, shift in [("Heldout controls + mutants", "independent_context", "#A74D32",.22),
          ("+ Independent Bap1 baseline", "with_independent_control_baseline", "#7D79A0",0),
          ("+ Heldout Bap1 RNA response", "plus_heldout_RNA", "#254C51",-.22)]:
        data=splits.loc[splits.adjustment.eq(adjustment)].set_index("outcome").reindex(list(METRICS))
        present=data['median'].notna().to_numpy()
        x=data.loc[present,'median'].to_numpy()
        errors=np.vstack([x-data.loc[present,'smallest'],data.loc[present,'largest']-x])
        axes[2].errorbar(x,rows[present]+shift,xerr=errors,fmt="o",color=color,ms=3,lw=1,capsize=2,label=label)
    axes[2].set_title("C  Adult control-split sensitivity",loc="left",fontweight="bold")
    axes[2].set_xlabel("Brd4 minus Etv1 r, median and range")
    axes[2].legend(loc="lower left",bbox_to_anchor=(-.02,-.23),frameon=False,fontsize=9)
    for ax in axes:
        ax.axvline(0,color="#777",ls="--",lw=.8)
        ax.set_ylim(-.6,len(METRICS)-.4)
        ax.grid(axis="x",color="#ddd",linewidth=.5,alpha=.7)
    axes[0].set_yticks(rows,labels=list(METRICS.values()))
    fig.subplots_adjust(left=.19,right=.98,top=.935,bottom=.22,wspace=.24)
    fig.savefig(FIG / "continuous_chromatin.png", dpi=220, bbox_inches="tight")
    fig.savefig(FIG / "continuous_chromatin.pdf", bbox_inches="tight")
    plt.close(fig)


def library_plot():
    data = pd.read_table(OUT / "continuous_chromatin_library_signatures.tsv.gz")
    data = data.query('population == "all" and feature == "exons" and external == "brd4_minus_etv1"')
    figs, axes = plt.subplots(2,2,figsize=(8.6,6.9))
    colors={0:"#557AA0",1:"#B26345"}
    for metric, ax in zip(("ac","enh","share","mc"),axes.ravel()):
        subset=data.loc[data.outcome.eq(metric)]
        for age,j in [('early',0),('adult',1)]:
            frame=subset.loc[subset.age.eq(age)].copy()
            frame['value']=frame.score-frame.loc[frame.genotype.eq(0),'score'].mean()
            for genotype,shift in [(0,-.16),(1,.16)]:
                grp=frame.loc[frame.genotype.eq(genotype)].sort_values('value')
                jitter=np.linspace(-.05,.05,len(grp)) if len(grp)>1 else np.zeros(len(grp))
                ax.scatter(j+shift+jitter,grp.value,c=colors[genotype],s=29,alpha=.85,
                           label=("Control" if genotype==0 else "Bap1 mutant") if age=='early' else None)
                ax.hlines(grp.value.mean(),j+shift-.09,j+shift+.09,color=colors[genotype],lw=1.3)
        ax.set_title(METRICS[metric],loc="left",fontweight="bold")
        units=subset.units.unique().item()
        ax.set_ylabel("Score relative to control mean ("+units+")")
        ax.axhline(0,color="#aaa",ls="--",lw=.8)
        ax.set_xticks([0,1],labels=["Early","Adult"])
        ax.set_xlim(-.5,1.5)
    handles,labels=axes[0,0].get_legend_handles_labels()
    figs.legend(handles,labels,loc="lower center",ncol=2,bbox_to_anchor=(.5,.035),frameon=False)
    figs.subplots_adjust(left=.16,right=.98,top=.95,bottom=.15,wspace=.40,hspace=.35)
    figs.savefig(FIG / "continuous_chromatin_libraries.png",dpi=220,bbox_inches="tight")
    figs.savefig(FIG / "continuous_chromatin_libraries.pdf",bbox_inches="tight")
    plt.close(figs)


if __name__ == "__main__":
    association_plot()
    library_plot()
