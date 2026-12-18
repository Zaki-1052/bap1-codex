#!/usr/bin/env python
# research/investigations/rna/plot_developmental_alignment.py
"""Visualize independent-control associations and directional fractions."""
import argparse
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

p=argparse.ArgumentParser()
p.add_argument("tables",type=Path)
p.add_argument("figures",type=Path)
a=p.parse_args()
stats=pd.read_table(a.tables/"rna_developmental_alignment_crossfit.tsv")
stats=stats[stats.min_control_mean==50]
sources=[("p12_tads","TAD release","#246d8e"),("p12_early_modality","Alternate release","#956bb3")]
if (stats.source=="salmon_all").any(): sources.append(("salmon_all","Salmon","#158d71"))
plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False})
fig,axes=plt.subplots(1,2,figsize=(10.8,4.7),gridspec_kw={"width_ratios":[1,1.25]})
fig.subplots_adjust(left=.10,right=.98,bottom=.28,top=.87,wspace=.75)
ax=axes[0]
ax.axhline(0,color=".55",lw=.9)
rng=np.random.default_rng(15)
for i,(src,label,color) in enumerate(sources):
    sub=stats[stats.source==src]
    split=sub[sub.split!="shared_all_controls"]
    naive=sub[sub.split=="shared_all_controls"]
    for j,key in enumerate(["pearson","spearman"]):
        x=j+(i-(len(sources)-1)/2)*.22
        parts=split[key].to_numpy()
        ax.scatter(x+rng.uniform(-.065,.065,len(parts)),parts,color=color,alpha=.6,s=15,
                   label=label if j==0 else None)
        ax.hlines(np.median(parts),x-.08,x+.08,color=color,lw=2)
        ax.scatter(x,naive[key].item(),marker="x",s=48,lw=1.6,color="black")
ax.set_xticks([0,1],labels=["Pearson","Spearman"])
ax.set_ylabel("Association across genes")
ax.set_title("Disjoint adult controls (35 splits)",loc="left",fontweight="bold",fontsize=10)
ax.legend(frameon=False,loc="upper left",fontsize=8)
fig.text(.10,.08,"Black ×: naive full-data correlation with shared adult controls.",fontsize=8)
ax=axes[1]
rows=[]
for src,label,color in sources:
    sub=stats[(stats.source==src)&(stats.split!="shared_all_controls")]
    for direction in ("up","down"):
        opp=sub[f"genotype_{direction}_strong_opposite_development_fraction"].mean()
        con=sub[f"genotype_{direction}_strong_concordant_development_fraction"].mean()
        rows.append((f"{label.removesuffix(' release')} {direction}\n(median n={int(sub[f'genotype_{direction}_n'].median())})",opp,con))
ys=np.arange(len(rows))
opposite=np.array([r[1] for r in rows])
concordant=np.array([r[2] for r in rows])
ax.barh(ys,opposite,color="#e29b44",label="Opposes development")
ax.barh(ys,concordant,left=opposite,color="#3386b1",label="Matches development")
ax.barh(ys,1-opposite-concordant,left=opposite+concordant,color="#e4e7e9",label="Small development effect")
ax.set_yticks(ys,labels=[r[0] for r in rows])
ax.invert_yaxis()
ax.set_xlabel("Mean fraction across splits")
ax.set_xlim(0,1)
ax.set_title("Genotype effects ≥ 0.5 log₂ in magnitude",loc="left",fontweight="bold",fontsize=10)
ax.legend(frameon=False,loc="upper center",bbox_to_anchor=(.50,-.19),ncol=1,fontsize=7.5)
fig.suptitle("Adult mutant RNA only weakly opposes normal maturation genome-wide",fontweight="bold")
for suffix in ("pdf","png"):
    fig.savefig(a.figures/f"rna_developmental_alignment.{suffix}",dpi=220)
plt.close(fig)
