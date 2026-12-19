# investigations/polycomb/code/plot_specificity.py
"""Technical caution for interpreting H3K36me3 at H3K27me3-rich locations."""
from plot_joint import *
from matplotlib.ticker import MultipleLocator

TEAL='#107365';PLUM='#903665';BROWN='#9E5A18';SLATE='#435880'
COLOR={'ctrl':TEAL,'mut':PLUM,'P21':SLATE,'P7':BROWN}
LABEL={'ctrl':'Adult control','mut':'Adult mutant','P21':'P21 ChIP','P7':'P7 ChIP'}

def banner(fig,x,y,letter,title,subtitle):
    fig.text(x,y,letter,fontsize=13.6,weight='bold',color=TEAL)
    fig.text(x+.026,y,title,fontsize=12.4,weight='bold',color=INK)
    fig.text(x+.026,y-.027,subtitle,fontsize=9.2,color=QUIET)

def figure():
    fig=plt.figure(figsize=(13.2,9.3))
    fig.text(.039,.962,'H3K36me3 signal at RNA-poor loci differs between assays',fontsize=18.3,weight='bold')
    fig.text(.040,.927,'Matched 4 kb windows on mm10   |   Each cohort is compared with the same 124 expressed gene bodies',fontsize=10.7,color=QUIET)
    banner(fig,.043,.866,'A','Regions rich in H3K27me3','200 RNA-poor sites compared with 3′ regions of expressed genes')
    banner(fig,.532,.866,'B','K36 signal across the K27 distribution','1,477 RNA-poor sites ranked by P21 H3K27me3 ChIP')
    ax=fig.add_axes([.108,.573,.343,.211])
    simple(ax)
    a=read(TAB/'laas_all_ratios.tsv.gz')
    b=read(TAB/'laas_all_libraries.tsv.gz')
    choose=lambda x:x[(x.mark=='H3K36me3')&(x.group=='both_upper_quartile')&(x.assay!='input')]
    allrows=choose(a).set_index('cohort')
    for i,label in enumerate(['ctrl','mut','P21','P7']):
        row=allrows.loc[label]
        assert row.n==200 and row.n_ref==124
        v=choose(b)[lambda x:x.cohort.eq(label)].ratio.to_numpy()
        np.testing.assert_allclose(row.ratio,v.mean())
        n=len(v)
        # Intervals represent genomic variation even when one published track precludes sample inference.
        ax.errorbar(i,row.ratio,yerr=[[row.ratio-row.chrom_low],[row.chrom_high-row.ratio]],fmt='_',ms=18,markeredgewidth=1.6,
                    color=INK,lw=1.1,capsize=3,zorder=3)
        xx=np.array([i]) if n==1 else i+np.linspace(-.155,.155,n)
        ax.scatter(xx,v,s=33,facecolor=COLOR[label],lw=.6,edgecolor='white',zorder=4)
        ax.text(i,row.chrom_high+.08,f'{row.ratio:.2f}',ha='center',va='bottom',fontsize=10,color=COLOR[label],weight='bold')
    ax.axhline(1,c=QUIET,lw=1,ls='--')
    ax.set_xlim(-.55,3.55)
    ax.set_ylim(0,1.96)
    ax.set_ylabel('H3K36me3 signal ratio')
    ax.set_yticks([0,.5,1,1.5])
    ax.set_xticks(range(4),['Adult control\nCUT&RUN, n = 6','Adult mutant\nCUT&RUN, n = 6','P21 ChIP\n1 track','P7 ChIP\n1 track'],fontsize=8.7)
    ax=fig.add_axes([.588,.573,.364,.211])
    simple(ax)
    c=read(TAB/'specificity_P21_gradients.tsv.gz')
    z=c[c.strict.eq('full')&c.mark.eq('H3K36me3')]
    for k in ['ctrl','mut','P21','P7']:
        y=z[z.cohort.eq(k)].sort_values('decile')
        assert y.n.sum()==1477
        ax.plot(y.decile,y.relative,marker='o',ms=4,lw=1.5,color=COLOR[k],label=LABEL[k])
    ax.axhline(1,color=QUIET,ls='--',lw=.8)
    ax.legend(frameon=False,ncol=2,loc='upper left',fontsize=9)
    ax.set_xlim(.75,10.25);ax.set_ylim(0,1.98);ax.set_xticks(range(1,11));ax.set_yticks([0,.5,1,1.5])
    ax.set_xlabel('H3K27me3 decile, lowest to highest')
    ax.set_ylabel('H3K36me3 signal ratio')
    banner(fig,.043,.441,'C','Sensitivity of the H3K27me3 result','Rank 4,752 H2AK119ub gains by changes in each K36 mark')
    banner(fig,.532,.441,'D','Sensitivity of local nuclear RNA','The same selected sites, evaluated in four held RNA pairs')
    d=read(TAB/'specificity_rank.tsv')
    d=d[d['mode'].str.endswith('pct')].copy()
    d['percent']=d['mode'].str.replace('pct','',regex=False).astype(int)
    data=[]
    for j,col in enumerate(['held_27','held_rna']):
        ax=fig.add_axes([[.108,.588][j],.175,[.343,.364][j],.187])
        simple(ax)
        ax.axhline(0,color=QUIET,lw=.8)
        ax.axvline(30,color='#9aa6b2',lw=.9,ls='--')
        for mark,text,color in [('k36me3','H3K36me3',PLUM),('k36me2','H3K36me2',TEAL)]:
            x=d[d.mark.eq(mark)].pivot(index='percent',columns='half',values=col)
            assert x.shape==(11,2)
            ax.fill_between(x.index,x.min(axis=1),x.max(axis=1),color=color,alpha=.18,edgecolor='none')
            ax.plot(x.index,x.mean(axis=1),color=color,lw=1.65,marker='o',ms=3.7,label=text)
            data.append(x.assign(mark=mark,endpoint=col,mean=x.mean(axis=1)).reset_index())
        ax.set_xlabel('Assumed fraction of the reference ratio (%)',fontsize=9.7)
        ax.set_xticks([0,20,40,60,80,100])
        ax.set_xlim(-2,102)
        if j==0:
            ax.set_ylabel('Δ log₂(high / low signal)',fontsize=9.7)
            ax.set_ylim(-1.26,.67)
            ax.legend(loc='upper right',ncol=1,fontsize=8.9,frameon=False)
        else:
            ax.set_ylabel('Difference in Δ log₂ CPM',fontsize=9.7)
            ax.set_ylim(-.32,.32)
            ax.yaxis.set_major_locator(MultipleLocator(.1))
            ax.text(100,.175,'H3K36me3',color=PLUM,ha='right',fontsize=9)
            ax.text(100,-.16,'H3K36me2',color=TEAL,ha='right',fontsize=9)
    write(pd.concat(data,ignore_index=True),TAB/'specificity_plot_curves.tsv')
    fig.text(.041,.083,'A–B   Points in A show individual tracks. Intervals resample chromosomes. These cohorts also differ in age, cell purification and antibody.',fontsize=9.2,color=QUIET)
    fig.text(.041,.057,'C–D   Subtract a hypothetical H3K27me3 component before ranking. The scale comes from the K36/K27 signal ratio in RNA-poor, K27-rich regions.',fontsize=9.2,color=QUIET)
    fig.text(.041,.031,'Shading spans two library splits. The curves show sensitivity to an assumption. They cannot measure antibody cross-reactivity.',fontsize=9.2,color=QUIET)
    save(fig,'specificity')
if __name__=='__main__':figure()
