# investigations/contacts/code/plot_development.py
"""Compartment trajectories on distinct libraries and expression at the linked gene starts."""
from plot_style import *
fig=plt.figure(figsize=(13.3,9.25))
heading(fig,'An early compartment shift persists in some regions and recedes in others',
   'H3K27me3 at P12 and adult   ·   P13 control PC1 > 0 and adult control PC1 < 0   ·   Selection and evaluation in separate Hi-C libraries',x=.045)
summary=tab('held_summary.tsv').set_index('subset')
folds=tab('held_folds.tsv')
lines=[]
for i,(key,title) in enumerate([('all','All marked transitions'),('higher','Adult ΔPC1 > 0.2'),('rest','Adult ΔPC1 ≤ 0.2')]):
    ax=fig.add_axes([.088+.305*i,.586,.242,.236])
    q=folds.loc[folds.subset==key]
    rec=summary.loc[key]
    panel(ax,'ABC'[i],title,f'{int(rec.n_min):,}–{int(rec.n_max):,} bins selected per split')
    ax.set_facecolor('#fbfcfc')
    ax.axhline(0,color='#94a4ad',ls=':',lw=1)
    for ix,(geno,col) in enumerate([('ctrl',BLUE),('mut',RUST)]):
        avg=[]
        pos=[.063*ix,1+.063*ix]
        for age,x in zip(['young','adult'],pos,strict=True):
            keycol=age+'_'+geno
            z=q.groupby(keycol)['held_'+keycol].mean()
            lines.extend([[key,age,geno,int(k),v] for k,v in z.items()])
            avg.append(z.mean())
            ax.scatter(x+np.linspace(-.037,.037,3),z,color=col,edgecolors='white',s=29,lw=.6,zorder=4)
        ax.plot(pos,avg,color=col,lw=1.6,zorder=2)
    ax.set_xticks([.03,1.03],['P13','Adult']);ax.set_xlim(-.28,1.33)
    ax.set_yticks([-.6,-.3,0,.3,.6,.9]);ax.set_ylim(-.72,.98)
    if i==0: ax.set_ylabel('Held-out mean PC1')
    ax.tick_params(labelsize=8.6)
    ax.text(.00,-.23,'Change in genotype effect',transform=ax.transAxes,fontsize=8.9,color=SECOND)
    ax.text(1,-.23,number(rec.interaction,3),transform=ax.transAxes,ha='right',fontsize=10.6,fontweight='bold')
tsv(pd.DataFrame(lines,columns=['selection','age','genotype','replicate','mean_PC1']),'switch_plot_libraries.tsv')
handles=[Line2D([0],[0],lw=1.5,marker='o',color=c,label=lab) for lab,c in [('Control',BLUE),('Mutant',RUST)]]
fig.legend(handles=handles,loc='lower left',bbox_to_anchor=(.045,.456),ncol=2,frameon=False,fontsize=9.5)
fig.text(.268,.471,'Each dot is one held-out Hi-C library averaged across the splits in which it was held out. Lines connect group means.',color=SECOND,fontsize=8.7)
fig.text(.045,.405,'D',fontsize=12,color=BLUE,fontweight='bold')
fig.text(.07,.405,'Adult RNA at gene starts in marked transitions',fontsize=11,fontweight='bold')
fig.text(.045,.379,'164 coding genes with usable RNA and a TSS in one of 160 selected bins',color=SECOND,fontsize=8.7)
g=tab('switch_atlas.tsv')
ax=fig.add_axes([.094,.142,.34,.214])
ax.axhline(0,color='#acb9c1',ls=':',lw=1);ax.axvline(.2,color='#8999a6',ls=':',lw=1)
for take,color,marker,label in [(~g.in_A,'#a1b4c1','o','Adult mutant PC1 ≤ 0'),
                        (g.in_A&~g.RNA_reversal,GREEN,'o','PC1 > 0'),
                        (g.in_A&g.RNA_reversal,PURPLE,'D','PC1 > 0 and RNA reversal')]:
    q=g.loc[take]
    ax.scatter(q.adult_change,q.adult,c=color,label=label,marker=marker,s=28,edgecolors='white',lw=.55,alpha=.94)
ax.set_ylabel('Adult nuclear RNA log₂ fold change')
ax.set_xlabel('Adult ΔPC1 at TSS (mutant minus control)')
ax.legend(loc='upper left',frameon=False,fontsize=8,borderaxespad=.25,markerscale=1)
ax.set_yticks([-1,0,1,2]);ax.set_ylim(-1.2,2.6)
fig.text(.507,.405,'E',fontsize=12,color=BLUE,fontweight='bold')
fig.text(.532,.405,'Seven genes with positive mutant PC1 and RNA reversal',fontsize=11,fontweight='bold')
fig.text(.507,.379,'Adult libraries relative to each gene’s mean early control RNA, shown at zero',fontsize=8.7,color=SECOND)
z=tab('switch_RNA_sample_log2.tsv').set_index('gene')
targets=g[g.in_A&g.RNA_reversal].sort_values('RNA_mut_vs_early_ctrl')
a=z.loc[targets.gene]
assert len(a)==7
a=a.sub(a.filter(regex='young_ctrl').mean(axis=1),axis=0)
ax=fig.add_axes([.571,.142,.372,.214])
ax.axhline(0,color='#8799a6',ls=':',lw=1)
for j,(name,row) in enumerate(a.iterrows()):
    for lab,col,sign in [('ctrl',BLUE,-1),('mut',RUST,1)]:
        h=row.filter(regex='adult_'+lab).to_numpy()
        center=j+sign*.185
        assert len(h)==7 and np.isfinite(h).all()
        ax.scatter(center+np.linspace(-.108,.108,7),h,color=col,s=18,edgecolors='white',lw=.45,zorder=3)
        ax.plot([center-.14,center+.14],[h.mean()]*2,color=INK,lw=1.15,zorder=4)
ax.set_xticks(np.arange(7),a.index,fontstyle='italic')
ax.set_yticks([-2,-1,0,1]);ax.set_ylim(-2.51,1.49)
ax.set_ylabel('Relative log₂(normalized count + 1)')
ax.set_xlim(-.56,6.56);ax.tick_params(labelsize=8.5)
ax.set_xlabel('Seven control and seven mutant libraries per gene')
fig.text(.045,.063,'RNA reversal requires lower control RNA with age and higher adult mutant RNA, each at adjusted P < 0.05. Of 93 genes declining with age, 26 have positive adult mutant PC1.',fontsize=8.45,color=SECOND)
fig.text(.045,.039,'D uses the adult workbook. E uses joint size factors on the common released genes. Early RNA is from P11–P12. Cohorts and assay batches differ between ages.',fontsize=8.45,color=SECOND)
fig.text(.045,.015,'These are bulk measurements. A positive compartment score cannot establish expression in each cell. The same adult RNA controls contribute to both contrasts.',fontsize=8.45,color=SECOND)
save(fig,'compartment_development')
