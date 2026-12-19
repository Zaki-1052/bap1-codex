#!/usr/bin/env python
# research/investigations/perturbation_rna/plot_aggregate.py
"""Display the released FANS coverage contrast on common long genes."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
FIG=HERE/"figures"
plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False,
                    "pdf.fonttype":42,"ps.fonttype":42})
COLORS={"etv1":"#3D779D","top1_2b":"#5D8762","bap1":"#B86616"}


def main():
    data=pd.read_table(OUT/"coverage_common_fans_effects.tsv.gz")
    ends=["etv1_ctrl_body5p_intronic","etv1_ctrl_body3p_intronic",
          "top1_2b_ctrl_body5p_intronic","top1_2b_ctrl_body3p_intronic"]
    e="etv1_intronic_gradient_pc0";t="top1_2b_intronic_gradient_pc0"
    long=data.loc[data.biotype.eq("protein_coding")&data.length.ge(100000)&
                  (data[ends]>=1).all(axis=1)].dropna(subset=[e,t])
    fig,axes=plt.subplots(1,2,figsize=(10.9,4.4),gridspec_kw={"width_ratios":[1,1.1]})
    ax=axes[0]
    for label,key in [("Etv1 KD",e),("Top1/Top2b KD",t)]:
        values=np.sort(long[key].to_numpy())
        y=np.arange(1,len(values)+1)/len(values)
        color=COLORS["etv1" if key==e else "top1_2b"]
        ax.step(values,y,where="post",label=f"{label} (mean {values.mean():+.3f})",color=color,lw=2)
    ax.axvline(0,color="#888888",lw=.8,ls="--")
    ax.set_ylim(0,1.02)
    ax.set_ylabel("Cumulative fraction of genes")
    ax.set_xlabel("Intronic 3′ minus 5′ log₂(KD/control)")
    ax.set_title(f"A   Shared long genes (n={len(long):,})",loc="left",fontweight="bold")
    ax.legend(loc="upper left",bbox_to_anchor=(.02,.90),frameon=False,fontsize=9)
    # All points are included; extreme tails are indicated rather than silently cropped.
    left=min(-.7,long[[e,t]].quantile(.005).min())
    right=max(.7,long[[e,t]].quantile(.995).max())
    ax.set_xlim(left,right)
    outside=int(((long[[e,t]]<left)|(long[[e,t]]>right)).sum().sum())
    if outside:
        ax.text(.03,.97,f"{outside} estimates outside display",ha="left",va="top",
                transform=ax.transAxes,color="#555555",fontsize=8.5)
    effects=pd.read_table(OUT/"coverage_length_matched_contrasts.tsv")
    effects=effects.loc[effects.stage.eq("adult")&effects.matching.eq("expression_and_state")&
                        effects.long_min.eq(100000)&(~effects.exclude_overlaps)].iloc[0]
    models=pd.read_table(OUT/"coverage_length_matched_bap1_library_models.tsv")
    model=models.loc[models.stage.eq("adult")&models.matching.eq("expression_and_state")&
                     models.long_min.eq(100000)&(~models.exclude_overlaps)].iloc[0]
    labels=["Bap1 adult exon RNA","Etv1 exon","Etv1 intronic","Top1/2b exon","Top1/2b intronic"]
    vals=[model.mut_minus_ctrl,effects.etv1_lfc_exon_union_pc1_median_centered,
          effects.etv1_lfc_intron_only_pc1_median_centered,
          effects.top1_2b_lfc_exon_union_pc1_median_centered,
          effects.top1_2b_lfc_intron_only_pc1_median_centered]
    ax=axes[1];y=np.arange(len(labels))[::-1]
    colors=[COLORS["bap1"],COLORS["etv1"],COLORS["etv1"],COLORS["top1_2b"],COLORS["top1_2b"]]
    for i,(v,c) in enumerate(zip(vals,colors)):
        ax.scatter(v,y[i],c=c,s=45,zorder=3)
        if i==0:
            ax.errorbar(v,y[i],xerr=[[v-model.ci_low],[model.ci_high-v]],fmt="none",c=c,capsize=3)
    ax.axvline(0,color="#888888",lw=.8,ls="--")
    ax.set_yticks(y,labels=labels)
    ax.set_ylim(-.6,len(labels)-.4)
    ax.set_xlabel("Long minus short gene RNA effect (log₂)")
    ax.set_title("B   Expression and state-balanced genes",loc="left",fontweight="bold")
    fig.subplots_adjust(wspace=.65,bottom=.22)
    fig.savefig(FIG/"aggregate_fans_gradients.png",dpi=220,bbox_inches="tight")
    fig.savefig(FIG/"aggregate_fans_gradients.pdf",bbox_inches="tight")
    plt.close(fig)


if __name__=="__main__":
    main()
