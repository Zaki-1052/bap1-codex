# research/code/core/graphics.py
"""Shared palette and rendering of original research panels."""
from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

INK="#1b293a"; SOFT="#526678"; GRID="#dae2e9"
WT="#18608a"; KO="#b7462f"; HMC="#007b69"; MC="#7a4da1"; TOTAL="#283243"
COLORS={"control":WT,"mutant":KO,"ctrl":WT,"mut":KO,"mc":MC,"hmc":HMC,"sum":TOTAL}
LABEL={"mc":"5mCG","hmc":"5hmCG","sum":"5mCG + 5hmCG"}
mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":9.7,"text.color":INK,"mathtext.default":"regular",
   "axes.labelcolor":INK,"axes.edgecolor":SOFT,"axes.spines.right":False,"axes.spines.top":False,
   "axes.labelsize":9.7,"axes.titlesize":11,"axes.titleweight":"bold","axes.titlepad":11,
   "axes.linewidth":.7,"xtick.color":INK,"ytick.color":INK,"xtick.labelsize":9,"ytick.labelsize":9,
   "ytick.major.width":.65,"xtick.major.width":.65,"lines.linewidth":1.9,"legend.frameon":False,
   "legend.fontsize":9,"pdf.fonttype":42,"ps.fonttype":42,"svg.fonttype":"none",
   "savefig.facecolor":"white","axes.unicode_minus":True})

def save(fig,path):
    path=Path(path)
    path.parent.mkdir(exist_ok=True,parents=True)
    for ext in ["pdf","png"]:
        fig.savefig(path.with_suffix("."+ext),dpi=190,facecolor="white",bbox_inches="tight",pad_inches=.12)
    plt.close(fig)

def panel(ax,letter,label):
    ax.set_title(f"{letter}   {label}",loc="left",pad=10)

def zero(ax):
    ax.axhline(0,color=SOFT,ls=(0,(3,3)),lw=.8,zorder=1)

def reference(ax):
    ax.set_axisbelow(True)
    ax.grid(axis="y",lw=.54,color=GRID,zorder=0)

def line_legend(ax,items,loc="best",columns=1,**kwargs):
    hs=[Line2D([0],[0],color=c,lw=2.5,label=name) for name,c in items]
    return ax.legend(handles=hs,ncols=columns,loc=loc,handlelength=1.45,columnspacing=1.25,**kwargs)

def points_legend(ax,items,loc="best",columns=1,**kwargs):
    hs=[Line2D([0],[0],marker="o",markeredgecolor="white",markersize=7,ls="none",markerfacecolor=c,label=name)
        for name,c in items]
    return ax.legend(handles=hs,ncols=columns,loc=loc,handlelength=1.15,columnspacing=1.25,**kwargs)

def write_labels(ax,label,xy=(.02,.96)):
    ax.text(*xy,label,transform=ax.transAxes,ha="left",va="top",fontsize=9,color=SOFT)

def groups_with_mean(ax,at,y,c,jit=.13,size=35):
    # Deterministic order and horizontal offsets. No inferred pairing along the x-axis.
    y=np.array(y)
    ax.scatter(at+np.linspace(-jit,jit,len(y)),y,color=c,edgecolor="white",linewidth=.65,s=size,zorder=4)
    ax.plot([at-jit*1.35,at+jit*1.35],[y.mean()]*2,c=c,lw=1.6,zorder=3)
