#!/usr/bin/env python
# research/investigations/perturbation_rna/plot_fans_gradient.py
"""Show the contribution of reused and distinct FANS controls to the RNA position contrast."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
FIG=HERE/"figures"
plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False,
                    "pdf.fonttype":42,"ps.fonttype":42})


def main():
    table=pd.read_table(OUT/"gradient_control_library_scores.tsv").query('variant=="sense" and population=="external_parent_main"')
    design=pd.read_table(OUT/"gradient_control_decomposition.tsv").query('variant=="sense" and population=="external_parent_main"').set_index("contrast")
    names=["shared_control","Etv_control_only","Top_control_only","Etv1_KD","Top1_2b_KD"]
    labels=["Shared\nctrl 1, 2","Etv1 only\nctrl 3–6","Top1/2b only\nctrl 7–10","Etv1\nKD","Top1/2b\nKD"]
    colors=["#626A70","#638FB5","#9AA981","#285B85","#507642"]
    fig,axs=plt.subplots(1,2,figsize=(11.3,4.75),gridspec_kw={"width_ratios":[1.22,1]})
    a=axs[0]
    for j,(name,color) in enumerate(zip(names,colors)):
        data=table.loc[table.group.eq(name)].sort_values("ratio_score")
        x=j+np.linspace(-.10,.10,len(data))
        a.scatter(x,data.ratio_score,s=26,c=color,alpha=.90)
        a.hlines(data.ratio_score.mean(),j-.19,j+.19,color=color,lw=1.6)
    a.set_xticks(range(len(names)),labels=labels,fontsize=9)
    a.set_ylabel("Mean distal / proximal intronic RNA (log₂)")
    a.set_title("A   Individual FANS libraries",loc="left",fontweight="bold")
    a.grid(axis="y",color="#ddd",lw=.5)
    b=axs[1]
    quantities=["Etv1_response","Top1_2b_response","KD_Etv_minus_Top","control_Etv_minus_Top","difference_in_response"]
    label=["Etv1 KD − control","Top1/2b KD − control","Etv1 KD − Top1/2b KD","Etv1 ctrl − Top1/2b ctrl","Difference in KD responses"]
    y=np.arange(len(quantities))[::-1]
    d=design.loc[quantities]
    err=np.vstack([d.effect-d.ci_low,d.ci_high-d.effect])
    b.errorbar(d.effect,y,xerr=err,fmt="o",c="#334C57",ms=4,lw=1.3,capsize=2.5)
    b.axvline(0,color="#777",ls="--",lw=.8)
    b.set_yticks(y,labels=label)
    b.set_xlabel("RNA position score difference (log₂)")
    b.set_title("B   Direct response decomposition",loc="left",fontweight="bold")
    b.grid(axis="x",color="#ddd",lw=.5)
    fig.subplots_adjust(left=.09,right=.98,bottom=.17,top=.93,wspace=.75)
    fig.savefig(FIG/"fans_gradient_controls.png",dpi=220,bbox_inches="tight")
    fig.savefig(FIG/"fans_gradient_controls.pdf",bbox_inches="tight")
    plt.close(fig)


if __name__=="__main__":
    main()
