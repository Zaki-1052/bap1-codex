# investigations/tet_reference/code/history_plot.py
"""Show assay-specific history contrasts with genomic uncertainty and samples."""
from plots import *
d=read(O/'history_primary_effects.tsv').query("mode=='r1' and mark=='h' and other in ['pc_early','gc_early','frank_early']")
rows=['pc_early','frank_early','gc_early']
fig,axs=plt.subplots(1,2,figsize=(11.6,5.3),sharey=True)
fig.subplots_adjust(left=.19,right=.976,wspace=.12,top=.72,bottom=.27)
fig.text(.027,.925,'Where does the spatial 5hmCG response distinguish late from early sites?',weight='bold',fontsize=14)
fig.text(.027,.856,'Late minus early for the center-versus-flank genotype effect, after matching PC P7 modification and CpG density',fontsize=10,color=grey)
for k,(ax,main,col,title) in enumerate(zip(axs,['pc_vs_mean','lab'],[blue,red],['A   Tet triple KO, Purkinje cells','B   Bap1 mutant, cerebellum'])):
    ax.set_title(title,weight='bold',fontsize=11,pad=12)
    ax.set_yticks([0,1,2],['Purkinje ATAC\nP0 to P56','Frank H3K27ac\nP7 to P60','Granule H3K27ac\nP10 to P20'])
    ax.set(xlim=(-5,6.7),ylim=(2.55,-.47),xlabel='Difference (percentage points)',xticks=[-4,-2,0,2,4,6])
    ax.axvline(0,lw=.85,ls='--',color='#7F919C',zorder=0)
    ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0,pad=7)
    for i,other in enumerate(rows):
        q=d[d.other==other].set_index('source')
        r=q.loc[main]
        ax.plot([r.lo,r.hi],[i,i],color=col,lw=2)
        ax.scatter(r.difference,i,color=col,s=52,zorder=3)
        ax.text(r.hi+.26,i,f'{r.difference:+.2f}',fontsize=9,color=col,va='center')
        if k==0:
            for tag,symbol in [('pc_vs_WT1','^'),('pc_vs_WT2','s')]:
                ax.scatter(q.at[tag,'difference'],i+.24,marker=symbol,s=34,color=col,alpha=.70)
        else:
            for j in range(4):
                ax.scatter(r['pair'+str(j)],i+.17+.065*j,s=20,color=col,alpha=.65)
    for cut in [.57,1.57]:ax.axhline(cut,color='#D7DFE6',lw=.8)
fig.text(.027,.127,'Lines show 95% chromosome intervals. Below each TKO mean are differences against WT1 (triangle) and WT2 (square).',fontsize=9)
fig.text(.027,.069,'The TKO libraries give one BS/OxBS pair. Smaller Bap1 dots show four differences within sex and batch. Raw TKO analysis uses R1 at Q20.',fontsize=9)
save(fig,'history')
