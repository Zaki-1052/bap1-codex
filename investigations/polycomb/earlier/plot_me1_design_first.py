# investigations/polycomb/code/plot_me1_design.py
"""Show library structure before and after selection, then validation across the two collections."""
import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm,LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from plot_joint import TAB,read,write,save,plt,simple,INK,QUIET,BLUE,AUB,PALE,GOLD
from plot_timing import panel

CHOSEN=['coding_depth_group','coding_depth_collection','coding_depth_main','coding_TMM_main']
LABELS=['Genotype only','+ Collection','+ Collection and sex','Collection and sex, TMM']


def pca(fig,ax,selection):
    x=read(TAB/'me1_pca_samples.tsv')
    summary=read(TAB/'me1_pca_summary.tsv')
    def subset(d):
        return d[(d.scope=='ref_raw')&(d.normalization=='depth')&(d.selection==selection)&(d['transform']=='log2')]
    data=subset(x)
    record=subset(summary).iloc[0]
    assert len(data)==8 and set(data['rep'])=={1,2,3,4}
    check=read(TAB/'me1_projection_R.tsv')
    check=check[(check['mark']=='map30')&check.normalization.eq('depth')&
                check.scope.eq('all' if selection=='all' else 'significant')].sort_values('pc')
    np.testing.assert_allclose(check.fraction,[record.pc1,record.pc2],atol=1.e-8)
    ax.axhline(0,color=PALE,lw=.9)
    ax.axvline(0,color=PALE,lw=.9)
    for r in data.itertuples(index=False):
        color=BLUE if r.condition=='ctrl' else AUB
        marker='o' if r.age=='P63' else 's'
        ax.scatter(r.pc1,r.pc2,marker=marker,s=54,color=color,linewidth=.7,edgecolor='white',zorder=4)
        offset=(6,3)
        if selection=='archive':
            cases={('mut',3):(6,7),('mut',4):(6,-12),('ctrl',3):(-12,-5),('ctrl',4):(6,2)}
            offset=cases.get((r.condition,r.rep),offset)
        ax.annotate(str(r.rep),(r.pc1,r.pc2),xytext=offset,textcoords='offset points',size=9.1,
                    color=color,weight='bold',zorder=5)
    if selection=='all':
        ax.set_xlim(-128,117);ax.set_ylim(-53,59)
    else:
        ax.set_xlim(-20,22);ax.set_ylim(-9.1,9.1)
    ax.tick_params(length=3)
    ax.set_xlabel(f'PC1  ({record.pc1:.1%} of variation)',labelpad=6)
    ax.set_ylabel(f'PC2  ({record.pc2:.1%})',labelpad=5)


def cohorts(fig,ax):
    y=read(TAB/'me1_coding_estimates.tsv.gz')
    genes=read(TAB/'coding_genes.tsv.gz').set_index('id')
    def change(age):
        q=y[y.model.eq('coding_depth_'+age)].set_index('id')[['logFC','q']]
        return q.add_suffix('_'+age)
    v=change('P63').join(change('P78'),how='inner')
    v=v.join(genes[['name','chrom','gene_bp']])
    a=v.logFC_P63.to_numpy()
    b=v.logFC_P78.to_numpy()
    check=read(TAB/'me1_coding_agreement.tsv')
    record=check[check['first'].eq('depth_P63')&check.second.eq('depth_P78')].iloc[0]
    assert len(v)==record.n_both
    np.testing.assert_allclose(np.corrcoef(a,b)[0,1],record.pearson,atol=1.e-8)
    significance=(v.q_P63<.05)&(v.q_P78<.05)
    assert significance.sum()==record.both_selected and np.sum(significance&(a*b>0))==record.same_both
    write(v.reset_index(),TAB/'me1_figure_collections.tsv.gz')
    cmap=LinearSegmentedColormap.from_list('density',['#b8cfd8','#549da6','#125865','#0b3147'])
    mesh=ax.hexbin(a,b,gridsize=70,mincnt=1,norm=LogNorm(vmin=1),cmap=cmap,linewidths=0)
    ax.axhline(0,color=QUIET,lw=.6,alpha=.6)
    ax.axvline(0,color=QUIET,lw=.6,alpha=.6)
    ax.set_xlim(-3.7,4.1);ax.set_ylim(-3.1,3.25)
    assert np.min(a)>-3.7 and np.max(a)<4.1 and np.min(b)>-3.1 and np.max(b)<3.25
    ax.set_xlabel('P63   log₂(mutant / control)',labelpad=6)
    ax.set_ylabel('P78   log₂(mutant / control)',labelpad=5)
    ax.text(.025,.95,f'Pearson r = {record.pearson:.2f}',transform=ax.transAxes,size=10.1,va='top')
    ax.text(.025,.86,f'{int(record.same_both):,} / {int(record.both_selected):,} agree in sign\namong calls at both ages',
            transform=ax.transAxes,size=9.0,va='top',color=QUIET)
    cb=fig.colorbar(mesh,cax=fig.add_axes([.453,.146,.009,.23]))
    cb.ax.set_ylabel('Genes per bin',labelpad=4,size=8.8)
    cb.ax.tick_params(labelsize=8)
    cb.outline.set_visible(False)


def designs(ax):
    d=read(TAB/'me1_coding_designs.tsv').set_index('model').loc[CHOSEN]
    assert d.n.eq(17936).all() and d.kept.eq(17834).all() and (d.gain+d.loss).equals(d.n_sig)
    x=np.arange(4)[::-1]
    for key,sign,color in [('loss',-1,BLUE),('gain',1,AUB)]:
        n=d[key].to_numpy()
        ax.barh(x,sign*n,height=.44,color=color,zorder=2)
        for pos,v in zip(x,n):
            ax.text(sign*(v+90),pos,f'{v:,}',va='center',ha='right' if sign<0 else 'left',color=color,size=9.4,weight='bold')
    ax.axvline(0,color=INK,lw=.85)
    ax.set_xlim(-3850,5300)
    ax.set_xticks([-3000,-1500,0,1500,3000,4500],['3,000','1,500','0','1,500','3,000','4,500'])
    ax.set_ylim(-.55,3.55)
    ax.set_yticks(x,LABELS,fontsize=9)
    ax.tick_params(axis='y',length=0,pad=6)
    ax.tick_params(axis='x',labelsize=8.8)
    ax.spines['left'].set_visible(False)
    ax.set_xlabel('Genes at FDR < 0.05',labelpad=6)
    keys=[Patch(facecolor=BLUE,label='Decreased'),Patch(facecolor=AUB,label='Increased')]
    ax.legend(handles=keys,loc='upper center',bbox_to_anchor=(.5,.003),ncol=2,frameon=False,
             borderaxespad=3.,fontsize=9.3)


def main():
    fig=plt.figure(figsize=(13.9,10.25))
    fig.text(.046,.974,'H3K27me1 variation depends on which intervals enter the PCA',size=17.7,weight='bold',va='top')
    fig.text(.046,.932,'Adult cerebellum    |    Four control and four Bap1 mutant samples    |    Same mapped fragments in A and B',
             size=10.5,color=QUIET,va='top')
    keys=[Line2D([],[],color=BLUE,lw=4,label='Control'),Line2D([],[],color=AUB,lw=4,label='Mutant'),
          Line2D([],[],marker='o',color=INK,lw=0,label='P63'),Line2D([],[],marker='s',color=INK,lw=0,label='P78')]
    fig.legend(handles=keys,ncol=4,frameon=False,loc='upper right',bbox_to_anchor=(.975,.947),fontsize=9.2,
               columnspacing=1.1,handlelength=1.15)
    panel(fig,.046,.868,'A','All 19,633 reported autosomal intervals','PC1 separates the two collections. PC2 separates genotypes.')
    panel(fig,.542,.868,'B','The 780 intervals called significant in the archive','PC1 now separates genotypes. Scores nearly reproduce Fig. S5A.')
    pca(fig,fig.add_axes([.104,.565,.349,.223]),'all')
    pca(fig,fig.add_axes([.610,.565,.340,.223]),'archive')
    panel(fig,.046,.449,'C','Genotype effects across collections','17,302 coding genes meet the count requirement at both ages.')
    panel(fig,.542,.449,'D','The model changes how many genes pass','17,936 coding genes in the test family. All models include genotype.')
    cohorts(fig,fig.add_axes([.104,.139,.335,.247]))
    designs(fig.add_axes([.687,.147,.271,.222]))
    fig.text(.046,.050,'Labels 1 and 2 are P63. Labels 3 and 4 are P78. Only library 2 in each group is female. Age and collection date coincide.',
             size=9.2,color=QUIET)
    fig.text(.046,.025,'A and B use log₂ depth-normalized fragment counts with a floor of one. C and D use edgeR on disjoint coding spans and mapped depth unless marked TMM.',
             size=9.2,color=QUIET)
    save(fig,'me1_design')


if __name__=='__main__':
    main()
