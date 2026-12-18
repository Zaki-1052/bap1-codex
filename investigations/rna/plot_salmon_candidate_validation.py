#!/usr/bin/env python
# research/investigations/rna/plot_salmon_candidate_validation.py
"""Compare candidate estimates across RNA quantifications and developmental stages."""
import argparse
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

p=argparse.ArgumentParser()
p.add_argument("tables",type=Path)
p.add_argument("figures",type=Path)
a=p.parse_args()
q=pd.read_table(a.tables/"all_candidate_quantifications.tsv")
# Use the same main genes for both stages. Slc23a1 omitted because direct
# adult strand-aware genome counts reveal negligible sense RNA.
wanted=["Tet1","Tet2","Tet3","Dnmt1","Dnmt3a","Dnmt3b","Bap1","Mecp2","Slc23a2","Slc2a3"]
specs={
    "early":[("early_workbook","TAD workbook (5+5)","#cc6d47"),
             ("early_workbook_adjusted","TAD age/sex fit (5+5)","#a3669e"),
             ("early_salmon_original_only_adjusted","Salmon original-only (5+3)","#2886a9"),
             ("early_salmon_no_largest_adjusted","Salmon no-largest (5+4)","#cc9a4b"),
             ("early_salmon_adjusted","Salmon age/sex fit (5+5)","#168e73")],
    "adult":[("adult_workbook","Adult workbook (7+7)","#cc6d47"),
             ("adult_te_adjusted","TE age/sex fit (7+7)","#a3669e"),
             ("adult_salmon_adjusted","Salmon age/sex fit (7+7)","#168e73")]
}
plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False})
fig,axs=plt.subplots(1,2,figsize=(11,6.9),sharey=True,sharex=True)
fig.subplots_adjust(left=.09,right=.98,top=.91,bottom=.24,wspace=.1)
for ax,(stage,entries) in zip(axs,specs.items()):
    present=[entry for entry in entries if entry[0] in q.source.unique()]
    if stage=="early" and "early_salmon_adjusted" in q.source.unique():
        present=[entry for entry in present if entry[0] not in ("early_salmon_original_only_adjusted","early_salmon_no_largest_adjusted")]
    ys=np.arange(len(wanted))
    ax.axvline(0,color=".5",lw=.8)
    for i in range(len(wanted)):
        if i%2==0:ax.axhspan(i-.49,i+.49,color="#e7edf1",alpha=.5,zorder=-1)
    for i,(key,label,color) in enumerate(present):
        x=q[q.source==key].set_index("gene_symbol").reindex(wanted)
        y=ys+(i-(len(present)-1)/2)*.16
        mask=x.log2FoldChange.notna()&x.lfcSE.notna()
        value=x.log2FoldChange[mask]
        err=np.array([value-x.ci95_low_log2[mask],x.ci95_high_log2[mask]-value])
        ax.errorbar(value,y[mask],xerr=err,fmt="o",markersize=3.5,capsize=2,lw=1,
                    color=color,label=label,alpha=.95)
        ring=mask & (x.padj<.05)
        ax.scatter(x.log2FoldChange[ring],y[ring],s=32,facecolor="none",edgecolor=color,lw=.8)
    ax.set_title("Early (P11/P12)" if stage=="early" else "Adult (P50–P126)",loc="left",fontweight="bold")
    ax.set_xlabel("log₂(mutant / control), 95% Wald CI")
    ax.set_yticks(ys,labels=wanted)
    # Shared y axis will be inverted once below.
    ax.legend(loc="upper center",bbox_to_anchor=(.5,-.09),ncol=1,frameon=False,fontsize=8)
axs[0].invert_yaxis()
fig.suptitle("Candidate RNA effects across independent quantification pipelines",fontweight="bold")
fig.text(.09,.012,"Outer rings: BH q < .05. Absent workbook genes omitted. Salmon uses transcriptome assignment and length-offset models.",fontsize=8)
for ext in ("pdf","png"):fig.savefig(a.figures/f"salmon_candidate_validation.{ext}",dpi=220)
plt.close(fig)
