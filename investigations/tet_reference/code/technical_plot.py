# investigations/tet_reference/code/technical_plot.py
"""Separate two sources of ambiguity on a fixed common set."""
from plots import *
from matplotlib.lines import Line2D
d=read(O/'technical_both.tsv.gz').query("support=='six' and mode=='r1_or_r2' and weight=='region' and layer=='dyad'")
rows=[('pc_late','core','Center'),('pc_late','flank','Flanks'),('pc_late','spatial','Center − flanks'),('long_both','body','Long genes')]
a=[('delta_h_wt1','TKO − WT1',blue),('delta_h_wt2','TKO − WT2',red)]
b=[('delta_h','Signed',blue),('delta_clip','Set negatives to zero',teal),('delta_pub','Published tracks',grey)]
fig,axs=plt.subplots(1,2,figsize=(12,5.6),sharey=True)
fig.subplots_adjust(left=.15,right=.98,top=.71,bottom=.24,wspace=.13)
fig.text(.025,.935,'How the control and estimator affect the TKO comparison',fontsize=16,fontweight='bold')
fig.text(.025,.873,'Adult Purkinje cells   /   4,744 later-accessible sites and 764 long genes   /   Same CpGs in all six raw channels',fontsize=10.5,color=grey)
used=[]
for ax,title,labels,xlim in zip(axs,['A   Compare controls separately','B   Combine controls and vary the estimate'],[a,b],[(-4.5,9),(-4.5,13)]):
    ax.axvline(0,color='#85949B',lw=1,ls='--',zorder=0)
    ax.axhline(2.53,color='#CCD8DB',lw=1,zorder=0)
    ax.set_title(title,fontsize=11,fontweight='bold',pad=27)
    handles=[]
    for j,(name,lab,color) in enumerate(labels):
        dy=(j-(len(labels)-1)/2)*.244
        handles.append(Line2D([],[],color=color,marker='o',lw=0,ms=6,label=lab))
        for i,(key,win,_) in enumerate(rows):
            r=d[(d.group==key)&(d.window==win)&(d.signal==name)].iloc[0]
            used.append(r)
            ax.plot([r.lo,r.hi],[i+dy,i+dy],color=color,lw=1.6)
            ax.scatter([r.estimate],[i+dy],color=color,s=35,zorder=3)
            ax.text(r.hi+.22,i+dy,f'{r.estimate:+.2f}',ha='left',va='center',color=color,fontsize=8.6,bbox=dict(facecolor='white',edgecolor='none',pad=.2))
    ax.legend(handles=handles,ncol=len(handles),loc='lower left',bbox_to_anchor=(0,1.005),frameon=False,fontsize=9,columnspacing=1.1,handlelength=.7,borderaxespad=0)
    ax.set(xlim=xlim,ylim=(3.51,-.51),xlabel='5hmCG difference (percentage points)')
    ax.set_yticks(range(len(rows)),[d[2] for d in rows])
    ax.tick_params(axis='y',length=0,pad=7)
    ax.spines['left'].set_visible(False)
fig.text(.025,.119,'A uses BS − OxBS per dyad. B pools WT counts within each channel and tests setting negative per-dyad estimates to zero.',fontsize=9.6)
fig.text(.025,.065,'Bars resample chromosomes (95%). One TKO pair. All estimates use the Q20 overlap with R1 preferred over R2 at each strand.',fontsize=9.6)
write(pd.DataFrame(used),O/'technical_plot.tsv')
save(fig,'technical')
