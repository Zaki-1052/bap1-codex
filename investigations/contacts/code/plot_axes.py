# investigations/contacts/code/plot_axes.py
"""Plot the unadjusted crossed groups and the split-sample overlap comparisons."""
from plot_style import *

fig=plt.figure(figsize=(13.0,8.75))
heading(fig,'H2AK119ub and compartment shifts track different parts of the CG response',
    'Adult cerebellum   ·   Mutant minus control   ·   87,797 autosomal bins of 25 kb   ·   17,587,064 CpGs measured in all 16 evoC libraries')
d=tab('axis25_grid.tsv')
for i,(outcome,title) in enumerate([('total','5mCG + 5hmCG'),('hmc','5hmCG'),('mc','5mCG')]):
    ax=fig.add_axes([.079+.309*i,.516,.256,.322])
    panel(ax,'ABC'[i],title,['Classified sum of modified CpGs','Hydroxymethylated fraction of CpGs','Methylated fraction of CpGs'][i])
    val=d.pivot(index='U_quintile',columns='PC_quintile',values=outcome).to_numpy()
    n=d.pivot(index='U_quintile',columns='PC_quintile',values='bins').to_numpy()
    assert n.sum()==87797
    heat=ax.imshow(val,cmap=RAMP,vmin=-2.8,vmax=2.8,aspect='auto',origin='lower')
    for j,k in np.ndindex(val.shape):
        col='white' if abs(val[j,k])>=1.66 else INK
        ax.text(k,j+.087,number(val[j,k]),color=col,ha='center',va='center',fontsize=10.8,fontweight='bold')
        ax.text(k,j-.208,f'{n[j,k]:,}',ha='center',va='center',color=col,fontsize=7.5)
    for l in np.arange(.5,4,.999999):
        ax.axvline(l,color='white',lw=1.3);ax.axhline(l,color='white',lw=1.3)
    ax.set_yticks(range(5),['1','2','3','4','5'])
    if i==0: ax.set_ylabel('Change in H2AK119ub rank\nquintile, low to high',labelpad=8)
    ax.set_xticks(range(5),['1','2','3','4','5'])
    ax.set_xlabel('ΔPC1 quintile    (toward B  →  toward A)',labelpad=5)
fig.text(.052,.425,'Cells show mean change in percentage points. Smaller numbers count bins.',color=SECOND,fontsize=9.0)
cbar=fig.colorbar(heat,cax=fig.add_axes([.643,.424,.286,.013]),orientation='horizontal',ticks=[-2,-1,0,1,2])
cbar.outline.set_visible(False); cbar.ax.tick_params(labelsize=8)
w=tab('balance_effects.tsv')
w=w[w['mode']=='baseline']
for i,(subject,ref,strata,desc) in enumerate([
    ('U','P',['ΔPC1 in lowest fifth','ΔPC1 in highest fifth'],'Higher vs lower H2AK119ub change'),
    ('P','U',['ΔH2AK119ub in lowest fifth','ΔH2AK119ub in highest fifth'],'Higher vs lower PC1 change')]):
    x0=.198+i*.477
    ax=fig.add_axes([x0,.147,.269,.164])
    fig.text(.051+i*.477,.351,'DE'[i],fontsize=12,fontweight='bold',color=BLUE)
    fig.text(.074+i*.477,.351,desc,fontsize=11,fontweight='bold')
    ax.axvline(0,color='#667685',lw=1,ls=':')
    ax.axhline(1.4,color='#d6e0e5',lw=.7)
    for tick,(row,b) in enumerate([(2.4,'1'),(.4,'5')]):
        test=subject+'_within_'+ref+b
        for j,metric in enumerate(['total','hmc','mc']):
            y=row+(.38-j*.38)
            a=w[(w.test==test)&(w.outcome==metric)].iloc[0]
            ax.plot([a.chrom_low,a.chrom_high],[y,y],lw=1.6,c=COLORS[metric],alpha=.8)
            ax.scatter(a.contrast,y,s=35,marker='o',color=COLORS[metric],edgecolors='white',linewidths=.6,zorder=4)
            ax.text(2.64,y,number(a.contrast),ha='right',va='center',fontsize=8.8,color=COLORS[metric])
    ax.set_yticks([2.4,.4],strata)
    ax.tick_params(axis='y',labelsize=8.1)
    ax.set_xticks([-1.5,-1,-.5,0,.5,1,1.5])
    ax.set_xlim(-1.56,2.67);ax.set_ylim(-.27,3.1)
    ax.set_xlabel('Difference in mean change (percentage points)')
handles=[Line2D([0],[0],lw=1.5,marker='o',color=COLORS[v],label=k) for k,v in
    [('5mCG + 5hmCG','total'),('5hmCG','hmc'),('5mCG','mc')]]
fig.legend(handles=handles,ncol=3,frameon=False,loc='lower center',bbox_to_anchor=(.5,.052),fontsize=9.3)
fig.text(.052,.032,'D and E compare extreme fifths after balancing sequence, starting chromatin and the other change across six sample splits.',fontsize=8.7,color=SECOND)
fig.text(.052,.014,'Lines show 95% chromosome bootstrap ranges with fixed weights. Group means use four adult evoC libraries per genotype.',fontsize=8.7,color=SECOND)
save(fig,'cg_axes')
