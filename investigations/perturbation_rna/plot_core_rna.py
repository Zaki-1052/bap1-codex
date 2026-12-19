#!/usr/bin/env python
# research/investigations/perturbation_rna/plot_core_rna.py
"""Core Brd4/FANS RNA associations, depth sensitivity and biological-library scores."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
FIG=HERE/"figures"
STAGES=("adult","adult_salmon","p12")
STAGE_NAMES=("Adult exon counts","Adult Salmon","P11/P12 Salmon")
PALETTE=("#2F6084","#8AAAC5","#A95A36")
PANELS=("brd4","etv1","top1_2b")
PANEL_NAMES=("Brd4","Etv1","Top1/2b")
plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False,
                    "pdf.fonttype":42,"ps.fonttype":42})


def point(ax,data,y,color,label,shift=0,field="pearson",low="lo",high="hi"):
    error=np.vstack([data[field]-data[low],data[high]-data[field]])
    ax.errorbar(data[field],y+shift,xerr=error,fmt="o",color=color,ms=4,lw=1.2,capsize=2,label=label)


def associations():
    d=pd.read_table(OUT/"core_pooled_normal_correlations.tsv").query('model=="plus_pooled_normal_TRAP"')
    depth=pd.read_table(OUT/"full_exon_equal_depth_sensitivity.tsv")
    lab=pd.read_table(OUT/"core_pooled_normal_bap1_library.tsv").query('population=="all" and model=="plus_pooled_normal_TRAP" and panel=="etv1_minus_brd4"')
    external=pd.read_table(OUT/"core_pooled_normal_external_direct.tsv").query('population=="all" and model=="plus_pooled_normal_TRAP" and panel=="etv1_minus_brd4" and normalization=="common_library_CPM"')
    fig,axes=plt.subplots(1,3,figsize=(12.5,4.6))
    y=np.arange(3)[::-1]
    for stage,color,label,shift in zip(STAGES,PALETTE,STAGE_NAMES,(.22,0,-.22)):
        f=d.loc[d.stage.eq(stage)&d.population.eq("all")].set_index("panel").loc[list(PANELS)]
        point(axes[0],f,y,color,label,shift)
    axes[0].set_yticks(y,labels=PANEL_NAMES)
    axes[0].set_title("A  Raw RNA, adjusted",loc="left",fontweight="bold")
    axes[0].set_xlabel("Partial Pearson r with Bap1 RNA")
    axes[0].legend(loc="lower left",bbox_to_anchor=(-.02,-.57),frameon=False,fontsize=9)
    for population,color,label,shift in [("all","#9B4D33","All common genes",.22),
             ("outside_selected","#587E6B","Without all published selections",0)]:
        f=d.loc[d.population.eq(population)&d.panel.eq("etv1_minus_brd4")].set_index("stage").loc[list(STAGES)].copy()
        f[["pearson","lo","hi"]]=f[["pearson","hi","lo"]].to_numpy()*-1
        point(axes[1],f,y,color,label,shift)
    f=depth.groupby("stage").brd4_minus_etv1.agg(pearson="median",lo="min",hi="max").loc[list(STAGES)]
    point(axes[1],f,y,"#747474","Equal depth & 6+6 (range)",-.22)
    axes[1].set_yticks(y,labels=STAGE_NAMES)
    axes[1].set_title("B  Brd4 minus Etv1",loc="left",fontweight="bold")
    axes[1].set_xlabel("Direct difference in r")
    axes[1].legend(loc="lower left",bbox_to_anchor=(-.02,-.57),frameon=False,fontsize=9)
    for data,color,label,shift,field in [(lab,"#A95A36","Bap1 biological libraries",.14,"mut_minus_ctrl"),
                                       (external,"#456E83","External biological libraries",-.14,"effect")]:
        f=data.set_index("stage").loc[list(STAGES)].copy()
        f[[field,"ci_low","ci_high"]]=f[[field,"ci_high","ci_low"]].to_numpy()*-1
        point(axes[2],f,y,color,label,shift,field,"ci_low","ci_high")
    axes[2].set_yticks(y,labels=STAGE_NAMES)
    axes[2].set_title("C  Brd4 minus Etv1 signature",loc="left",fontweight="bold")
    axes[2].set_xlabel("Direct weighted log₂ RNA response")
    axes[2].legend(loc="lower left",bbox_to_anchor=(-.02,-.57),frameon=False,fontsize=9)
    for ax in axes:
        ax.axvline(0,color="#777",ls="--",lw=.8)
        ax.grid(axis="x",color="#ddd",lw=.6)
        ax.set_ylim(-.6,2.6)
    fig.subplots_adjust(left=.08,right=.99,top=.92,bottom=.43,wspace=.78)
    fig.savefig(FIG/"core_raw_rna.png",dpi=220,bbox_inches="tight")
    fig.savefig(FIG/"core_raw_rna.pdf",bbox_inches="tight")
    plt.close(fig)


def biological_libraries():
    data=pd.read_table(OUT/"core_library_scores.tsv")
    colors={"control":"#7C9CB0","perturbed":"#B56348"}
    fig,axes=plt.subplots(2,2,figsize=(9.8,6.9))
    for j,stage in enumerate(("adult","p12")):
        ext=data.loc[data.stage.eq(stage)&data.study.eq("external")]
        a=axes[0,j]
        for i,panel in enumerate(PANELS):
            x=ext.loc[ext.panel.eq(panel)].copy()
            x["relative"]=x.score-x.loc[x.condition.eq("control"),"score"].mean()
            for condition,shift in [("control",-.15),("perturbed",.15)]:
                group=x.loc[x.condition.eq(condition)].sort_values("relative")
                jitter=np.linspace(-.07,.07,len(group))
                a.scatter(i+shift+jitter,group.relative,s=22,c=colors[condition],alpha=.90,
                          label=condition.capitalize() if i==0 and j==0 else None)
                a.hlines(group.relative.mean(),i+shift-.09,i+shift+.09,color=colors[condition],lw=1.2)
        a.axhline(0,c="#aaa",ls="--",lw=.8)
        a.set_xticks(range(3),labels=PANEL_NAMES)
        a.set_title(("A" if j==0 else "B")+"  External RNA: "+("adult Bap1" if j==0 else "P11/P12 Bap1")+" weights",loc="left",fontweight="bold")
        a.set_ylabel("Score relative to control mean (log₂)")
        b=axes[1,j]
        lab=data.loc[data.stage.eq(stage)&data.study.eq("Bap1")]
        scores=lab.pivot(index="sample",columns="panel",values="score")
        meta=lab[["sample","condition"]].drop_duplicates().set_index("sample")
        scores=scores.join(meta)
        values=scores.brd4-scores.etv1
        values=values-values.loc[scores.condition.eq("control")].mean()
        for i,condition in enumerate(("control","perturbed")):
            group=values.loc[scores.condition.eq(condition)].sort_values()
            jitter=np.linspace(-.10,.10,len(group))
            b.scatter(i+jitter,group,s=26,c=colors[condition],alpha=.9)
            b.hlines(group.mean(),i-.16,i+.16,color=colors[condition],lw=1.3)
        b.axhline(0,c="#aaa",ls="--",lw=.8)
        b.set_xticks((0,1),labels=("Control","Bap1 mutant"))
        b.set_title(("C" if j==0 else "D")+"  "+("Adult" if j==0 else "P11/P12")+" Bap1 RNA",loc="left",fontweight="bold")
        b.set_ylabel("Brd4 − Etv1 signature (log₂)")
        b.set_xlim(-.4,1.4)
    handles,labels=axes[0,0].get_legend_handles_labels()
    fig.legend(handles,labels,loc="lower center",ncol=2,bbox_to_anchor=(.5,.02),frameon=False)
    fig.subplots_adjust(left=.12,right=.98,top=.95,bottom=.13,hspace=.34,wspace=.40)
    fig.savefig(FIG/"core_rna_library_scores.png",dpi=220,bbox_inches="tight")
    fig.savefig(FIG/"core_rna_library_scores.pdf",bbox_inches="tight")
    plt.close(fig)


if __name__=="__main__":
    associations()
    biological_libraries()
