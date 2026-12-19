# reviews/audit_contacts/plot_finest.py
"""Compare adult effect estimates under three explicit representative-selection rules."""
from pathlib import Path
import numpy as np
import pandas as pd
import sys
import matplotlib as mpl
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D

out=Path(sys.argv[1])
d=pd.read_table(out/'associations.tsv')
t=pd.read_table(out/'calls.tsv')
print(pd.__version__,np.__version__,mpl.__version__)
mpl.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none','pdf.fonttype':42})
ink='#112F44'
specs={'historical':('Previous FDR','#7b8189'),'finest':('Finest resolution','#156168'),'cluster':('Cluster test','#ad5031')}
rows=['ATAC_up','ATAC_down','K27ac_up','K27ac_down','K27me3_up','K27me3_down','K119ub_up','K119ub_down','DEG_up','DEG_down']
labels=['ATAC ↑','ATAC ↓','H3K27ac ↑','H3K27ac ↓','H3K27me3 ↑','H3K27me3 ↓','H2AK119ub ↑','H2AK119ub ↓','RNA ↑','RNA ↓']
fig=plt.figure(figsize=(10.1,7.5),facecolor='white')
fig.text(.035,.944,'How much depends on the choice of loop coordinates?',fontweight='bold',color=ink,fontsize=17)
fig.text(.035,.900,'Adult Bap1 cKO versus control. Each query is compared with the remaining tested regions in the same assay.',fontsize=10,color=ink)
for i,(tar,title) in enumerate([('loops_up','Overlap with gained loop anchors'),('loops_down','Overlap with lost loop anchors')]):
    ax=fig.add_axes([.195+i*.405,.235,.345,.530])
    ax.axvline(0,color='#445461',lw=1.0)
    for j in [1,3,5,7,9]:
        ax.axhspan(j-.5,j+.5,color='#f2f6f8',zorder=-2)
    for pos,(model,(name,colour)) in enumerate(specs.items()):
        q=d[(d.rule==model)&(d.target==tar)].set_index('query').loc[rows]
        vals=q.log2OR.to_numpy()
        err=np.vstack([q.log2OR-q.lo,q.hi-q.log2OR])
        assert (err>=0).all() and q.lo.min()>-3.3 and q.hi.max()<3.3
        ax.errorbar(vals,np.arange(10)+(pos-1)*.225,xerr=err,fmt='o',color=colour,markersize=4,elinewidth=1.4)
    ax.set_yticks(range(10),labels if i==0 else ['']*10,fontsize=10)
    ax.set_xlim(-3.3,3.3)
    ax.set_ylim(9.5,-.5)
    ax.set_xticks(np.arange(-3,4))
    ax.tick_params(axis='both',length=0,pad=5,colors=ink)
    ax.set_xlabel('log₂ odds ratio',fontsize=10,color=ink)
    ax.set_title(title,fontsize=11,color=ink,pad=9,fontweight='bold')
    for s in ax.spines.values():s.set_visible(False)
legend=[]
for model,(name,colour) in specs.items():
    u=t[(t.rule==model)&(t.age=='adult')].iloc[0]
    legend.append(Line2D([],[],marker='o',ls='-',color=colour,lw=1.5,label=f'{name}   {u.up+u.down:,} / {u.n:,}'))
fig.legend(handles=legend,ncol=3,loc='upper left',bbox_to_anchor=(.025,.877),frameon=False,fontsize=9)
fig.text(.035,.118,'Ratios compare query and other regions at fixed adult 3 × 3 loop calls under each rule. Bars span the middle 95% of',fontsize=9,color=ink)
fig.text(.035,.092,'10,000 whole-chromosome resamples. These ranges describe spatial variability conditional on the measured libraries.',fontsize=9,color=ink)
fig.text(.035,.048,'Legend counts give differential calls / tested clusters. The cluster test adjusts for competing locations within a cluster.',fontsize=9,color=ink)
for ext in ['png','pdf','svg']:fig.savefig(out/('comparison.'+ext),dpi=150)
plt.close(fig)
print('PASS')
