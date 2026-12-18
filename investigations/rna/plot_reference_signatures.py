#!/usr/bin/env python
# research/investigations/rna/plot_reference_signatures.py
"""Independent published adult sorted-nucleus marker signature contrasts."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

p=argparse.ArgumentParser()
p.add_argument("tables",type=Path)
p.add_argument("figures",type=Path)
a=p.parse_args()
d=pd.read_table(a.tables/"xu_reference_signature_effects.tsv")
families=["Granule","Purkinje","Basket","Astrocyte","Oligo","OPC"]
sources={
    "early":[("p12_tads","TAD age/sex-adjusted","#cc6d47"),("salmon_p12","Salmon age/sex-adjusted","#168e73")],
    "adult":[("adult","Adult workbook age/sex-adjusted","#cc6d47"),("adult_te","TE age/sex-adjusted","#9563a9"),
             ("salmon_adult","Salmon age/sex-adjusted","#168e73")]
}
plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False})
fig,axs=plt.subplots(1,2,figsize=(9.7,4.5),sharey=True,sharex=True)
fig.subplots_adjust(left=.15,right=.98,bottom=.29,top=.87,wspace=.14)
for ax,(stage,entries) in zip(axs,sources.items()):
    entries=[r for r in entries if r[0] in d.source.unique()]
    ys=np.arange(len(families))
    ax.axvline(0,color=".55",lw=.8)
    for i in range(len(families)):
        if i%2==0:ax.axhspan(i-.49,i+.49,color="#e7edf1",alpha=.5,zorder=-1)
    for i,(src,label,color) in enumerate(entries):
        dd=d[(d.source==src)&(d.model=="adjusted")&(d.top_n==100)].set_index("cell_class").reindex(families)
        y=ys+(i-(len(entries)-1)/2)*.22
        vals=dd.log2_effect
        err=np.array([vals-dd.ci95_low,dd.ci95_high-vals])
        ax.errorbar(vals,y,xerr=err,fmt="o",markersize=4,capsize=2,color=color,lw=1,label=label)
        sig=dd.padj_classes<.05
        ax.scatter(vals[sig],y[sig],s=38,facecolor="none",edgecolor=color,lw=.8)
    ax.set_yticks(ys,labels=families)
    ax.set_title("P11/P12" if stage=="early" else "Adult",loc="left",fontweight="bold")
    ax.set_xlabel("Mutant minus control mean marker log₂ RNA score")
    ax.legend(loc="upper center",bbox_to_anchor=(.5,-.15),ncol=1,frameon=False,fontsize=8)
axs[0].invert_yaxis()
fig.suptitle("Top 100 independently defined sorted-nucleus cell-type markers",fontweight="bold")
fig.text(.15,.018,"Error bars: 95% CI. Outer circles: BH q < .05 across six reference classes. Marker scores quantify RNA abundance; cell proportions remain undetermined.",fontsize=8)
for ext in ("pdf","png"):fig.savefig(a.figures/f"reference_signature_validation.{ext}",dpi=220)
plt.close(fig)
