# reviews/strand_biology/plot_tet.py
"""Draw paired motif effects for WGBS and ACE in the mouse TET3 perturbation reference."""
import argparse
import platform
from datetime import datetime, timezone
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from tet_panel import reverse

CORES=["ACGA","CCGA","CCGT"]
COLORS=["#006c78","#7853a4","#ac440e"]
INK="#142a3e"


def assemble(rates):
    all_rates=pd.read_csv(rates/"expanded_nonCGI.tsv",sep="\t").set_index("hexamer")
    both=pd.read_csv(rates/"quartets.tsv",sep="\t").query("scope=='expanded_nonCGI'")
    pairs=all_rates[all_rates.mcgw_minus_rc==1]
    result=[]
    for assay in ("WGBS","ACE"):
        for core in CORES:
            sites=pairs[pairs.index.str.slice(1,5)==core]
            means=both[(both.assay==assay)&(both.quartet==core)]
            assert len(sites)==16 and len(means)==10
            values=sites[assay+"_minus_rc_pp_per_h"]*12
            expected=12*means[means.libraries=="mean"].mean_pp_h.item()
            assert np.isclose(expected,values.mean())
            for word,value in values.items():
                result.append([assay,core,reverse(core),"hexamer",word,reverse(word),value])
            for rec in means.itertuples():
                result.append([assay,core,reverse(core),"summary" if rec.libraries=="mean" else
                               "two_libraries",rec.libraries,"",12*rec.mean_pp_h])
    return pd.DataFrame(result,columns=["assay","core","other","kind","name","rc","difference_pp"])


def draw(d, out):
    plt.rcParams.update({"font.size":10, "text.color":INK,"axes.labelcolor":INK,
                         "xtick.color":INK,"ytick.color":INK,"pdf.fonttype":42,
                         "axes.spines.top":False,"axes.spines.right":False})
    fig, axes=plt.subplots(1,2,figsize=(10.6,5.8))
    fig.subplots_adjust(left=.087,right=.975,top=.756,bottom=.225,wspace=.24)
    fig.text(.04,.945,"TET3 induction in mouse embryonic stem cells",fontweight="bold",fontsize=17)
    fig.text(.04,.888,"Each comparison subtracts the reverse complement from the strand matching [AC]CG[AT].",
             fontsize=11)
    for ax,assay,title,ticks in zip(axes,("WGBS","ACE"),
        ("A   Loss of WGBS protection, 6 to 18 h","B   Gain of ACE protection, 0 to 12 h"),
        ([-4,0,4,8,12],[-12,-6,0,6,12,18,24]),strict=True):
        ax.set_title(title,fontweight="bold",loc="left",pad=14,fontsize=12)
        ax.set_xlim(-.52,2.52)
        ax.set_ylim((-5.8,12.9) if assay=="WGBS" else (-15.5,27.5))
        ax.set_yticks(ticks)
        ax.set_ylabel("Difference in change (percentage points)",labelpad=5)
        ax.set_xticks(range(3),labels=[s+" − "+reverse(s) for s in CORES])
        ax.tick_params(length=0,pad=6)
        ax.grid(axis="y",color="#e2e6ea",lw=.75)
        ax.axhline(0,color="#5e7181",lw=1)
        ax.set_axisbelow(True)
        ax.spines[["bottom","left"]].set_color("#c0cbd4")
        for j,(core,color) in enumerate(zip(CORES,COLORS,strict=True)):
            view=d[(d.assay==assay)&(d.core==core)]
            v=view.loc[view.kind=="hexamer","difference_pp"].to_numpy()
            pairs=view.loc[view.kind=="two_libraries","difference_pp"].to_numpy()
            assert len(v)==16 and len(pairs)==9 and np.isclose(pairs.mean(),v.mean())
            # Positions reflect lexicographic order only. Each hexamer, not each site, has equal weight.
            ax.scatter(j+np.linspace(-.29,.045,len(v)),v,s=23,c=color,alpha=.75,lw=0)
            ax.scatter(j+np.linspace(.145,.31,len(pairs)),pairs,s=21,marker="s",
                       facecolors="none",edgecolors=INK,lw=.75)
            ax.plot([j-.32,j+.08],[v.mean()]*2,color=INK,lw=1.6)
            ax.text(j-.12,max(v.max(),0)+(.65 if assay=="WGBS" else .95),f"{v.mean():+.2f}",
                    ha="center",va="bottom",fontweight="bold",fontsize=10)
    fig.text(.04,.107,"Dots show the 16 pairs of six-base sequences per group. Lines and labels give their means.",
             fontsize=10)
    fig.text(.04,.063,"Squares show means for the nine ways to choose one of three libraries at each endpoint. Choices share libraries.",
             fontsize=9.7)
    fig.text(.04,.021,"Ravichandran et al. (2022), GSE159205 and GSE199083. Calls outside CpG islands. Vertical scales differ.",
             fontsize=9,color="#476177")
    fig.savefig(out/"tet.pdf",metadata={"CreationDate":None,"ModDate":None})
    fig.savefig(out/"tet.png",dpi=185)
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("rates",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    print(datetime.now(timezone.utc),platform.python_version(),np.__version__,pd.__version__,mpl.__version__)
    table=assemble(a.rates)
    table.to_csv(a.out/"tet_plot.tsv",sep="\t",index=False,float_format="%.10g")
    draw(table,a.out)
    print(table.query("kind=='summary'").to_string(index=False))
    print(datetime.now(timezone.utc),"complete")
