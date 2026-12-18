#!/usr/bin/env python
# research/investigations/rna/plot_adult_candidate_pairs.py
"""Plot animal-level candidate effects with metadata matched adult comparisons."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

p=argparse.ArgumentParser()
p.add_argument("tables",type=Path)
p.add_argument("figures",type=Path)
a=p.parse_args()
x=pd.read_table(a.tables/"adult_candidate_pair_sample_counts.tsv")
s=pd.read_table(a.tables/"adult_candidate_pair_sensitivity.tsv")
genes=["Tet1","Tet2","Tet3","Dnmt1","Dnmt3a","Dnmt3b","Bap1","Mecp2",
       "Slc23a1","Slc23a2","Slc2a1","Slc2a3","Eomes","Hcrtr2"]
plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False})
fig,ax=plt.subplots(figsize=(8.5,6.8))
fig.subplots_adjust(left=.15,right=.97,top=.94,bottom=.14)
ax.axvline(0,color=".6",lw=.8)
y=np.arange(len(genes))
for i in range(len(genes)):
    if i%2==0:ax.axhspan(i-.48,i+.48,color="#e7edf1",alpha=.5,zorder=-1)
palette={50:"#395ca3",82:"#2b968b",113:"#b5a33c",122:"#cd734c",126:"#a65595"}
for i,gene in enumerate(genes):
    d=x[(x.gene_symbol==gene)&(x.assignment==0)].sort_values(["age_days","control_sample"])
    if not len(d):continue
    offset=np.linspace(-.19,.19,len(d))
    for j,row in enumerate(d.itertuples()):
        ax.scatter(row.log2_difference,i+offset[j],color=palette[row.age_days],s=24,
                   alpha=.9)
    v=s[s.gene_symbol==gene]
    est=v.mean_log2_pair_difference.iloc[0]
    # Envelope of confidence intervals across the four plausible pairings.
    ax.hlines(i,v.ci95_low.min(),v.ci95_high.max(),color="black",lw=.9)
    ax.scatter(est,i,marker="D",s=32,facecolor="white",edgecolor="black",lw=.8)
ax.set_yticks(y,labels=genes)
ax.invert_yaxis()
ax.set_xlabel("Within matched metadata comparison: log₂(mutant/control), normalized count + 1")
ax.set_title("Adult candidate RNA effects across individual metadata matches",loc="left",fontweight="bold")
handles=[plt.Line2D([],[],marker='o',linestyle='none',color=c,label=f"P{age}",markersize=5)
         for age,c in palette.items()]
handles.append(plt.Line2D([],[],marker='D',linestyle='-',color='black',markerfacecolor='white',
                         label='Mean, 95% CI envelope',markersize=5))
ax.legend(handles=handles,loc="upper center",bbox_to_anchor=(.5,-.085),ncol=6,frameon=False,fontsize=8)
fig.text(.15,.015,"Comparison pairs match age, sex, birth and collection dates. Litter pairing is unspecified.",fontsize=8)
for ext in ("png","pdf"):fig.savefig(a.figures/f"adult_candidate_pair_robustness.{ext}",dpi=220)
plt.close(fig)
