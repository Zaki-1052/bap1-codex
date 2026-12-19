# verification/figure.py
"""Both assay coefficients and mean effects on identical CpGs, with physical pool contrasts."""
from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
SOURCE=HERE.parent/"reviews/audit_primary"
s=pd.read_table(SOURCE/"transfer.tsv")
q=pd.read_table(SOURCE/"assignments.tsv")
ink="#162e42"
light="#475f77"
colors={"KR":"#70469d","Ac":"#087962"}
mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"text.color":ink,"axes.edgecolor":"#95a6b4",
                     "pdf.fonttype":42,"svg.fonttype":"none","axes.labelcolor":ink,"xtick.color":ink})
fig=plt.figure(figsize=(12.6,8.25))
def txt(x,y,v,size=10,color=ink,weight="normal",**kw):
    fig.text(x,y,v,fontsize=size,va="center",color=color,weight=weight,**kw)
def signed(v):
    return f"{v:+.2f}".replace("-","−")
def gen_line(x1,x2,y):
    fig.add_artist(Line2D([x1,x2],[y,y],lw=.65,color="#cbd6df",transform=fig.transFigure,zorder=-1))
txt(.04,.95,"Bap1 loss weakens strand bias even where modified CG rises",20,weight="bold")
txt(.04,.899,"Adult mutant minus control in mouse cerebellum. Both assays measure the same CpGs in each comparison.",11,light)
txt(.04,.837,"Chromatin group",11,weight="bold")
txt(.245,.837,"A    Change in mean modification",12,weight="bold")
txt(.633,.837,"B    Change in strand bias",12,weight="bold")
txt(.245,.799,"Percentage points",10,light)
txt(.633,.799,"Percentage points per sequence score SD",10,light)
levels=[8,7,6,5,2.8,1.8,.8,-.2]
axes=[fig.add_axes([left,.268,.267,.478]) for left in [.246,.635]]
styles=[(-12,9,[-10,-5,0,5]),(-2.8,1.4,[-2,-1,0,1])]
for ax,(lo,hi,ticks) in zip(axes,styles):
    ax.set_xlim(lo,hi)
    ax.set_ylim(-.8,9.7)
    ax.set_xticks(ticks)
    ax.set_yticks([])
    for k in ["left","right","top"]:
        ax.spines[k].set_visible(False)
    ax.axvline(0,ls="-",color="#66798b",lw=1,zorder=0)
    ax.grid(axis="x",color="#e1e9ee",lw=.75)
    ax.set_axisbelow(True)
def fy(y):
    return .268+(y+.8)/10.5*.478
rows=[]
show=["M1","M2","F1","F2"]
for i,(key,label) in enumerate([("KR","Higher H3K4me3 and RING1B"),("Ac","Lower H3K27ac")]):
    color=colors[key]
    top=levels[4*i]+1.05
    textq=q[(q["mode"]=="core")&(q.label=="all")&(q.arm==key)]
    assert len(textq)==8 and (textq.groupby("pair").size()==2).all()
    txt(.04,fy(top),label,11,color,"bold")
    desc=f"{textq.sites.min():,}–{textq.sites.max():,} CpGs in {textq.windows.min():,}–{textq.windows.max():,} windows"
    txt(.40,fy(top),desc,9.5,color,ha="center",bbox=dict(facecolor="white",edgecolor="none",pad=2))
    t_mean=textq.T_ctrl_mean.mean()
    txt(.775,fy(top),f"Adult control total (evoC)    {t_mean:.1f}%",9.5,color,ha="center",
        bbox=dict(facecolor="white",edgecolor="none",pad=2))
    for j,(tag,measurement) in enumerate([("T","Total   ·   evoC"),("EM","Total   ·   EM-seq"),
                                          ("M","5mCG   ·   evoC"),("H","5hmCG   ·   evoC")]):
        y=levels[i*4+j]
        txt(.055,fy(y),measurement,10.2,ink,weight="bold" if j<=1 else "normal")
        for k,field in enumerate(["mean","slope"]):
            ax=axes[k]
            term=tag+"_d_"+field
            sub=s[(s["mode"]=="core")&(s.label=="all")&(s.arm==key)&(s["item"]==term)]
            assert len(sub)==1
            z=sub.iloc[0]
            val=textq.groupby("pair")[term].mean().reindex(show)
            np.testing.assert_allclose(val,z[show].to_numpy(float),atol=1e-9)
            np.testing.assert_allclose(val.mean(),z.value,atol=1e-9)
            assert ax.get_xlim()[0]<min(z.lo,val.min()) and max(val.max(),z.hi)<ax.get_xlim()[1]
            rows.append(z)
            ax.plot([z.lo,z.hi],[y-.225]*2,color=color,lw=2.3,solid_capstyle="butt",zorder=2)
            ax.scatter(z.value,y-.225,s=46,color=color,edgecolors="white",linewidth=.65,zorder=4)
            for h,p in enumerate(show):
                ax.scatter(val[p],y+.025+h*.146,s=14,facecolor="white",edgecolors=color,lw=.95,
                           marker="o" if h<2 else "s",zorder=3)
            txt([.573,.962][k],fy(y),signed(z.value),10.6,color,"bold",ha="right")
gen_line(.04,.965,.771)
gen_line(.04,.965,.206)
txt(.04,.172,"A",10.5,ink,"bold")
txt(.06,.172,"Both strands contribute equally. Both groups normally gain ≥20 points of modified CG from P12 to adult in separate control pools.",9.8,light)
txt(.04,.137,"B",10.5,ink,"bold")
txt(.06,.137,"The slope relates the difference between strands to their difference in a DNMT3A sequence score. A decrease indicates weaker alignment.",9.8,light)
txt(.04,.089,"Solid dots and bars show means and 95% genomic intervals from chromosome omissions. Open symbols show the four adult pool comparisons",9.5,light)
txt(.04,.056,"(male circles, female squares). Both assays use the same 24 adults in three-mouse pools. The measurements cannot identify a single DNA duplex.",9.5,light)
pd.DataFrame(rows).to_csv(HERE/"figure_data.tsv",sep="\t",index=False)
for fmt in ["pdf","png","svg"]:
    fig.savefig(HERE/("same_sites."+fmt),dpi=210)
plt.close(fig)
print("Verified all eight assignments per arm, the 16 displayed estimates and 64 sample values.")
