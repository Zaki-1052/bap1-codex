#!/usr/bin/env python
# research/investigations/perturbation_rna/plot_summary.py
"""Figures for published RNA panels and independent normal maturation comparisons."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
FIG=HERE/"figures"
COLORS={"adult":"#285E83","adult_salmon":"#77A6C4","p12":"#B86616"}
STAGES={"adult":"Adult exon counts","adult_salmon":"Adult Salmon","p12":"P11/P12 Salmon"}

plt.rcParams.update({"font.size":10,"axes.labelsize":10,"axes.spines.top":False,
                    "axes.spines.right":False,"figure.facecolor":"white",
                    "pdf.fonttype":42,"ps.fonttype":42})


def save(fig,name):
    fig.savefig(FIG/f"{name}.png",dpi=210,bbox_inches="tight")
    fig.savefig(FIG/f"{name}.pdf",bbox_inches="tight")
    plt.close(fig)


def forest(ax, data, keys, labels, xlabel, title, value, low, high):
    ypos=np.arange(len(keys))[::-1]
    shifts={"adult":.23,"adult_salmon":0,"p12":-.23}
    for stage,shift in shifts.items():
        subset=data.loc[data.stage.eq(stage)].set_index("contrast")
        points=subset.loc[keys]
        y=ypos+shift
        x=points[value].to_numpy()
        err=np.vstack([x-points[low],points[high]-x])
        ax.errorbar(x,y,xerr=err,fmt="o",ms=4,capsize=2.5,lw=1.1,color=COLORS[stage],label=STAGES[stage])
    ax.axvline(0,color="#8A8A8A",ls="--",lw=.9)
    ax.set_yticks(ypos,labels=labels)
    ax.set_ylim(-.6,len(keys)-.4)
    ax.set_xlabel(xlabel)
    ax.set_title(title,loc="left",fontweight="bold",fontsize=11)


def signatures():
    data=pd.read_table(OUT/"specificity_adjusted_library_models.tsv")
    data=data.loc[data.matching.eq("plus_normal_specificity")]
    fig,axes=plt.subplots(1,2,figsize=(11.5,4.5),gridspec_kw={"width_ratios":[1,1.15]})
    forest(axes[0],data,["etv1_gain_minus_loss","brd4_gain_minus_loss","top1_2b_gain_minus_loss"],
           ["Etv1 (FANS)","Brd4 (TRAP)","Top1/2b (FANS)"],
           "Bap1 mutant − control (log₂ signature score)",
           "A   Published gains relative to losses","mut_minus_ctrl","ci_low","ci_high")
    forest(axes[1],data,["brd4_loss_only_minus_etv1_loss_only","brd4_long_loss_minus_etv1_long_loss"],
           ["Brd4-only minus Etv1-only\nloss genes",
            "Brd4 minus Etv1\nlong-loss genes"],
           "Bap1 mutant − control (log₂ RNA contrast)",
           "B   Direct comparison of loss panels","mut_minus_ctrl","ci_low","ci_high")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,loc="lower center",ncol=3,frameon=False,fontsize=9,bbox_to_anchor=(.5,.01))
    axes[1].set_xlim(-.78,.12)
    fig.subplots_adjust(wspace=.65,bottom=.27)
    save(fig,"perturbation_library_signatures")


def maturation():
    m=pd.read_table(OUT/"sepp_bap1_correlations.tsv")
    m=m[(m.min_bap1_ctrl==10)&(m.min_cpm_both==1)]
    s=pd.read_table(OUT/"normal_library_models.tsv")
    s=s[s.matching.eq("length_baseline")]
    fig,axes=plt.subplots(1,2,figsize=(12,5.1),gridspec_kw={"width_ratios":[1,1.1]})
    keys=["P7_diff2_vs_GCP","P14_defined_vs_diff2","P14_vs_P7_all",
          "adult_vs_P14_defined"]
    labels=["P7 differentiating vs progenitor","P14 defined vs differentiating","P14 vs P7 all granule",
            "Adult vs P14 defined granule"]
    forest(axes[0],m,keys,labels,"Pearson r: Bap1 RNA vs normal RNA change",
        "A   Per-gene Sepp maturation effects","pearson","pearson_low","pearson_high")
    forest(axes[1],s,[k+"_abs0.585" for k in keys]+["zhao_selected_d8_minus_d4"],
        ["P7 differentiation","P14 differentiation","P14 vs P7 granule","Adult vs P14 defined granule",
         "Zhao d8 vs d4 sync-TRAP"],
        "Bap1 mutant − control (log₂ late/early RNA score)",
        "B   Individual Bap1 library maturation scores","mut_minus_ctrl","ci_low","ci_high")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,loc="lower center",ncol=3,frameon=False,fontsize=9,bbox_to_anchor=(.5,.01))
    fig.subplots_adjust(wspace=.75,bottom=.25)
    save(fig,"normal_maturation_alignment")


def effect_distribution():
    effects=pd.read_table(OUT/"published_gene_bap1_effects.tsv.gz")
    groups=[("etv1","loss","Etv1 down"),("etv1","gain","Etv1 up"),
            ("brd4","loss","Brd4 down"),("brd4","gain","Brd4 up"),
            ("top1_2b","loss","Top1/2b down"),("top1_2b","gain","Top1/2b up"),
            ("etv1_loss","loss","Etv1 long down"),("brd4_loss","loss","Brd4 long down")]
    fig,axes=plt.subplots(2,1,figsize=(11.2,8.7),sharex=False)
    for ax,stage in zip(axes,("adult","p12")):
        values=[]; labels=[]
        for panel,direction,text in groups:
            sel=effects[(effects.panel==panel)&(effects.direction==direction)&
                        (effects.stage==stage)&(effects.baseline>=10)&
                        effects.chrom.str.match(r"chr([1-9]|1[0-9])$",na=False)&effects.bap1.notna()]
            values.append(sel.bap1.to_numpy())
            labels.append(f"{text.replace(' long down',' long\\ndown')}\n(n={len(sel)})".replace("\\n","\n"))
        parts=ax.violinplot(values,positions=np.arange(len(values)),showmedians=True,
                            showextrema=False,widths=.78)
        for v,g in zip(parts["bodies"],groups):
            palette={"etv1":"#3D779D","brd4":"#AC613A","top1_2b":"#5D8762",
                     "etv1_loss":"#3D779D","brd4_loss":"#AC613A"}
            v.set_facecolor(palette[g[0]]); v.set_alpha(.55)
        parts["cmedians"].set_color("#303030");parts["cmedians"].set_linewidth(1.3)
        for i,x in enumerate(values):
            # Actual points make the sparse tails and outliers visible.
            jitter=np.random.default_rng(4751+i).uniform(-.25,.25,len(x))
            ax.scatter(np.repeat(i,len(x))+jitter,x,c="#484848",alpha=.23,s=5,linewidths=0)
        ax.axhline(0,color="#7A7A7A",ls="--",lw=.8)
        ax.set_ylabel("Bap1 log₂(mutant/control)")
        ax.set_title(STAGES[stage],loc="left",fontweight="bold",fontsize=11)
        ax.set_xticks(np.arange(len(values)),labels,rotation=0,ha="center")
        ax.tick_params(axis="x",labelbottom=True,labelsize=9)
        ax.set_ylim(-3.5,2.2)
        # Indicate how many extreme estimates lie outside this visual range.
        omitted=sum(((x < -3.5)|(x > 2.2)).sum() for x in values)
        if omitted:
            ax.text(.995,.96,f"{omitted} estimates outside display limits",transform=ax.transAxes,
                    ha="right",va="top",color="#555555",fontsize=9)
    fig.subplots_adjust(hspace=.38,bottom=.14)
    save(fig,"published_gene_effect_distributions")


def main():
    FIG.mkdir(exist_ok=True)
    signatures()
    maturation()
    effect_distribution()


if __name__=="__main__":
    main()
