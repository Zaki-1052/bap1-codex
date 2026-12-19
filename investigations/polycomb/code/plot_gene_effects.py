# investigations/polycomb/code/plot_gene_effects.py
"""A gene-level comparison of RNA differences and the spatial specificity of the H3K27me3 effect."""
from plot_timing import panel,BROWN,MIST,MINT,PLUM
from plot_joint import *

BLUE2='#25798a';GREY='#a6b5be'
def animals(ax):
    s=read(TAB/'timing_gene_rna_samples.tsv')
    s=s[(s.contrast=='expressed')&(s.measure=='log_counts_plus_1')]
    mods=read(TAB/'timing_gene_rna_models.tsv')
    mods=mods[(mods.contrast=='expressed')&(mods.measure=='log_counts_plus_1')].set_index('age')
    meta=read(R/'investigations/rna/tables/public_rnaseq_biology.tsv').set_index('accession')
    assert len(s)==s['sample'].nunique()==24
    s=s.join(meta[['sex','age_days']],on='sample',validate='1:1')
    simple(ax)
    ax.axhline(0,color=QUIET,lw=.7,zorder=1)
    for j,(age,key,col) in enumerate([('p12','P11_P12',BLUE2),('adult','adult',PLUM)]):
        for i,gt in enumerate(['ctrl','mut']):
            q=s[(s.stage==age)&(s.condition==gt)].sort_values(['age_days','sex','sample'])
            x=i+2.45*j
            offset=np.linspace(-.18,.18,len(q))
            for k,r in enumerate(q.itertuples()):
                ax.scatter(x+offset[k],r.difference,marker='o' if r.sex=='female' else '^',
                           s=38,edgecolor=col,facecolor=col if i else 'white',lw=1.2,zorder=4)
            ax.hlines(q.difference.mean(),x-.27,x+.27,color=col,lw=1,zorder=2)
        v=mods.at[key,'estimate']
        ax.text(.5+2.45*j,.075,f'Adjusted Δ {v:+.2f}'.replace('-','−'),ha='center',size=10,color=col,weight='bold')
    ax.set_xlim(-.48,3.92);ax.set_ylim(-.43,.11)
    ax.set_xticks([0,1,2.45,3.45],['P11–12\ncontrol','P11–12\nmutant','Adult\ncontrol','Adult\nmutant'])
    ax.set_ylabel('Upper − lower gene group\nmean log₂(normalized count + 1)',labelpad=9)
    ax.legend(handles=[Line2D([],[],ls='none',color=QUIET,marker=m,markersize=5.3,label=s) for m,s in [('^','Male'),('o','Female')]],
             frameon=False,loc='lower left',fontsize=9,columnspacing=.65,handletextpad=.2,ncol=2)

def gene_scatter(ax):
    d=read(TAB/'gene_illustration.tsv.gz')
    simple(ax);ax.axvline(0,color=QUIET,lw=.7);ax.axhline(0,color=QUIET,lw=.7)
    for g,lab,color,alpha,s in [('lower','Lower quarter',BLUE2,.77,14),('upper','Upper quarter',PLUM,.77,14)]:
        z=d[d.quarter.eq(g)]
        assert len(z)==190
        ax.scatter(z.local_K27,z.log2_adult_genotype,c=color,alpha=alpha,s=s,edgecolor='white',lw=.3,label=f'{lab} (190)')
    ax.set_xlim(-.69,2.6);ax.set_ylim(-2.72,.88)
    ax.set_xlabel('Adult H3K27me3 change at summit, log₂(1 + signal)',labelpad=6)
    ax.set_ylabel('Adult nuclear RNA log₂ fold change',labelpad=7)
    ax.legend(loc='upper right',frameon=False,fontsize=9,markerscale=1.7,handletextpad=.3)

def loc(ax):
    d=read(TAB/'gene_cross_location.tsv')
    d=d[d.scheme.eq('projection')]
    marks=['me3','ac','ub','atac','z']
    ax.set_axisbelow(True);ax.grid(axis='x',color=PALE,lw=.7)
    ax.axvline(0,color=QUIET,lw=.85)
    for j,(k,tag,c) in enumerate([('local','Summit',PLUM),('tss','Gene start',BLUE2),('interior','Other interior',BROWN)]):
        q=d[d.area.eq(k)].set_index('assay').loc[marks]
        xx=q.estimate.to_numpy();lo=q.chr_low.to_numpy();hi=q.chr_high.to_numpy()
        ax.errorbar(xx,np.arange(5)[::-1]+.218*(1-j),xerr=np.stack([xx-lo,hi-xx]),fmt=['o','s','D'][j],
                    ms=5.4,elinewidth=1.35,color=c,capsize=2,label=tag)
    ax.set_yticks(range(5),['H2A.Z','ATAC','H2AK119ub','H3K27ac','H3K27me3'])
    ax.set_ylim(-.55,4.55);ax.set_xlim(-1,.43)
    ax.set_xlabel('Adult genotype effect on log₂(upper / lower signal)',labelpad=7)
    ax.legend(loc='lower center',bbox_to_anchor=(.5,.99),ncol=3,columnspacing=1.5,handletextpad=.45,frameon=False,fontsize=8.8)

def adjustment(ax):
    d=read(TAB/'gene_rematch.tsv')
    names=['same_genes','early_RNA','promoter_H3K27','promoter_ac','promoter','body','both']
    q=d[d.measure.eq('log2_adult_genotype')].set_index('contrast').loc[names]
    y=np.arange(len(names))[::-1]
    ax.set_axisbelow(True);ax.grid(axis='x',color=PALE,lw=.7);ax.axvline(0,color=INK,lw=.9)
    a=q.estimate.to_numpy()
    ax.errorbar(a,y,xerr=np.stack([a-q.chr_low,q.chr_high-a]),fmt='o',ms=6.7,mew=.7,mec='white',lw=1.5,
                capsize=2.7,color=BLUE2)
    for j,t0 in enumerate(a):
        ax.text(.048,y[j],f'{t0:+.3f}'.replace('-','−'),size=9,weight='bold',va='center')
    ax.set_yticks(y,['Local match','Add early RNA','+ Gene start H3K27me3','+ Gene start H3K27ac',
                     '+ Gene start panel','+ Interior panel','+ Both panels'])
    ax.set_xlim(-.39,.141);ax.set_ylim(-.55,6.55)
    ax.set_xticks([-.3,-.2,-.1,0,.1])
    ax.set_xlabel('Difference in adult RNA log₂ fold changes',labelpad=7)

def run():
    fig=plt.figure(figsize=(14.9,11.2),facecolor='white')
    fig.text(.047,.973,'Greater RNA loss can accompany a smaller local H3K27me3 increase',weight='bold',size=18,va='top')
    fig.text(.047,.936,'We grouped 760 expressed genes by the adult H3K36me2 change at one active intragenic H2AK119ub gain per gene.',size=10.9,va='top',color=QUIET)
    panel(fig,.052,.885,'A','The RNA difference widens with age','Matched upper and lower quarters. One point per library.')
    panel(fig,.545,.885,'B','The response varies across genes','One H3K36me2 split before matching. Each dot is one gene.')
    animals(fig.add_axes([.11,.595,.323,.215]))
    gene_scatter(fig.add_axes([.623,.595,.32,.215]))
    panel(fig,.052,.48,'C','The H3K27me3 gap is largest at the summit','The same 701 genes contribute to all three locations.')
    panel(fig,.545,.48,'D','The RNA gap narrows after further matching','Each + row adds to the early RNA match in the same 701 genes.')
    loc(fig.add_axes([.123,.184,.313,.198]))
    adjustment(fig.add_axes([.694,.184,.254,.198]))
    fig.text(.05,.11,'Mutant minus control throughout. Upper and lower refer to H3K36me2 change. The local match balances H2AK119ub and H3K27ac at the selected site.',
             color=QUIET,size=9.4)
    fig.text(.05,.085,'In A, lines give unadjusted means. The Δ estimates account for age, sex and collection strata. The early and adult RNA groups have 10 and 14 mice.',
             color=QUIET,size=9.4)
    fig.text(.05,.06,'Bars in C and D show 95% chromosome intervals conditional on the samples and weights. Each additional chromatin panel uses all five measurements in C.',
             color=QUIET,size=9.4)
    save(fig,'gene_effects')
if __name__=='__main__':run()
