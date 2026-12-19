# reviews/final/rna/plot.py
"""Distinguish RNA detection probability from reproducibility between sample strata."""
from common import *
from graphics import *
HERE=Path(__file__).resolve().parent
BASE=R/'investigations/rna/tables'
CUT=['q_only','q_and_1.5_fold','test_1.5_fold']
NAMES=['q < .05','q < .05 and estimate >1.5×','Test against 1.5×']
C=['#1a6697','#735098','#bd542e']


def counts(ax,scope,title):
    data=read(HERE/'equal_n.tsv').query("model=='adjusted' and scope==@scope")
    ax.set_title(title,loc='left')
    reference(ax)
    for i,criterion in enumerate(CUT):
        z=data[data.criterion==criterion]
        a=z.n[z.id=='early'].item(); b=z.n[z.id=='adult'].item()
        v=z.n[z.id.str.startswith('adult_')].to_numpy()
        assert len(v)==21
        # Triple arranged vertically. Each equal-size point is an overlapping subset.
        y=3-i
        for yy,xx,col in [(y+.21,a,C[0]),(y-.21,b,C[2])]:
            ax.scatter(xx,yy,color=col,s=47,ec='white',lw=.6,zorder=3)
            ax.text(xx+43,yy,f'{xx:,}',va='center',color=col,fontsize=8.5,weight='bold')
        ax.scatter(v,y+.12*np.sin(np.arange(len(v))*5.1),s=18,color=C[1],alpha=.75,lw=.35,edgecolor='white')
        ax.text(max(v)+50,y,f'{int(np.median(v)):,}',va='center',color=C[1],fontsize=8.6,weight='bold')
    ax.set(yticks=[3,2,1],yticklabels=NAMES,ylim=(.52,3.48),xlim=(0,1840),
           xlabel='Genes meeting the specified rule',xticks=[0,400,800,1200,1600])


def magnitudes(ax):
    panel(ax,'C','Concordance of the RNA change between distinct biological groups')
    q=read(HERE/'cross_products.tsv').query("panel=='genes50' and scale=='raw'")
    q=q[q.source.isin(['workbook','DESeq'])]
    variants=read(HERE/'cross_strata.tsv').query("scale=='raw' and same_stage==True")
    for i,key in enumerate(['DESeq','workbook']):
        for j,(time,color) in enumerate([('p12',C[0]),('adult',C[2])]):
            a=q[(q.source==key)&q.metric.eq(time+'_cross')].iloc[0]
            v=variants.loc[(variants.source==key)&(variants.left.str.match('P1[12]_')==(j==0)),'product']
            assert len(v)==(3 if j==0 else 10) and np.isclose(a['mean'],v.mean())
            assert min(v)>-.01 and max(v)<.107
            y=2-i+.163*(1-2*j)
            ax.scatter(v,y+.086+np.linspace(-.043,.043,len(v)),s=19,color=color,alpha=.57,ec='white',lw=.4,zorder=3)
            ax.hlines(y,a.genome_lo,a.genome_hi,lw=2.4,color=color,zorder=4)
            ax.scatter(a['mean'],y,marker='D',s=47,color=color,ec='white',lw=.6,zorder=5)
    ax.axvline(0,color=SOFT,lw=.7,ls=':')
    ax.set(yticks=[2,1],yticklabels=['Salmon, 10,333 genes','Workbook, 8,768 genes'],ylim=(.61,2.39),
         xlabel='Mean product of two mutant–control log₂ differences',xlim=(-.01,.107))
    reference(ax)


if __name__=='__main__':
    fig=plt.figure(figsize=(13.0,8.1))
    fig.text(.038,.95,'The apparent increase in RNA dysregulation depends on the comparison',weight='bold',fontsize=16.7)
    fig.text(.038,.906,'Cerebellar nuclear RNA   •   Age- and sex-adjusted DESeq2 on 24 public libraries   •   Mutant relative to control in either direction',color=SOFT,fontsize=10.7)
    handles=[Line2D([0],[0],color=col,marker='o',ms=6,lw=0,label=label) for col,label in zip(C,
          ['P11–12, 5 per genotype','Adult, all 21 choices of 5 per genotype (label is median)','Adult, 7 per genotype'])]
    fig.legend(handles=handles,loc='upper left',bbox_to_anchor=(.032,.887),ncol=3,fontsize=9.6,columnspacing=1.9)
    counts(fig.add_axes([.183,.544,.292,.246]),'standard','A   All modeled genes at each age')
    counts(fig.add_axes([.677,.544,.292,.246]),'common','B   Same 10,333 genes at both ages')
    magnitudes(fig.add_axes([.183,.205,.65,.213]))
    notes=['A uses 22,196 early and 21,398 full adult genes before independent filtering. B requires ≥50 estimated fragments per sample on average at each age.',
           'The first two rows test against zero. Row three tests for absolute effects exceeding log₂(1.5) at q < .05. Most subsets share animals.',
           'C shows each pair of distinct age, sex and collection groups. Diamonds are means with 95% intervals over chromosome omissions. The same animals enter both analyses.',
           'Larger positive products indicate greater agreement in direction and magnitude. The early comparison lacks a P11 female control and uses three groups. Adults have five.']
    for i,s in enumerate(notes):fig.text(.038,.117-.028*i,s,color=SOFT,fontsize=9)
    save(fig,HERE/'rna_comparison')
