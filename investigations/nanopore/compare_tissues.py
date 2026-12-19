# investigations/nanopore/compare_tissues.py
"""Compare TET association estimates on a common set of dyads with two independent tissue labels."""
from figures import plt,Line2D,np,pd,INK,CORE,GRID,GREY,H,VIOLET,PAPER,TAB,read,write,body,signed,finish

CASES=[('Li_loss_Cb_stable','Cortex loss, cerebellum stable',5.96),
       ('Li_stable_Cb_loss','Cortex stable, cerebellum loss',4.93),
       ('Li_loss_Cb_loss','Loss in both tissues',3.9),
       ('Li_loss_lt40','Less than 40% modified',2.07),
       ('Li_loss_40to60','40% to below 60%',1.03),
       ('Li_loss_ge60','At least 60%',0.)]
ASSAYS=[('ACE_H','Cortical neurons, ACE-seq',VIOLET,'o'),('nanopore_H','Whole cerebellum, nanopore',H,'D')]


def main():
    scores=read(TAB/'cortex.tsv.gz')
    counts=read(TAB/'cortex_support.tsv',dtype={'split':str})
    z=scores[(scores.version=='neuron')&scores.estimate.eq('common_TM')&
             scores.group.isin([s[0] for s in CASES])&scores.measure.isin([q[0] for q in ASSAYS])]
    n=counts[(counts.version=='neuron')&(counts.kind=='strand')].groupby('group').dyads.agg(['min','max'])
    assert len(z)==24
    data=z.merge(n,left_on='group',right_index=True,how='left',validate='m:1')
    assert not data.isna().any().any()
    write(data,TAB/'tissue_figure.tsv')
    fig=plt.figure(figsize=(12.9,8.35))
    fig.text(.035,.944,'5hmCG on TET-favored sequences varies with the tissue losing modification',
             fontsize=16.3,weight='bold')
    fig.text(.035,.901,'Slopes in percentage points per reference SD of TET 5mC-substrate preference. The two assays use the same CpGs within each row.',
             color=GREY,fontsize=10.2)
    handles=[Line2D([0],[0],ls='-',color=col,marker=marker,ms=5.,label=name) for key,name,col,marker in ASSAYS]
    fig.legend(handles=handles,loc='upper left',bbox_to_anchor=(.026,.883),fontsize=9.5,ncol=2,frameon=False)
    bottom,height=.15,.615
    ylim=(-.55,6.66)
    def yfig(y):return bottom+height*(y-ylim[0])/(ylim[1]-ylim[0])
    for title,y in [('Matched positions in two tissue trajectories',6.6),
                    ('All cortical losses by cortical P39 endpoint',2.96)]:
        fig.text(.035,yfig(y),title,weight='bold',fontsize=10.2,va='center',zorder=8,
                 bbox=dict(facecolor=PAPER,pad=1,edgecolor='none'))
    for group,label,y in CASES:
        low,high=n.loc[group]
        text=f'{low:,} CpGs' if low==high else f'{low:,}–{high:,} CpGs'
        fig.text(.035,yfig(y)+.012,label,fontsize=9.95,va='center',weight='bold')
        fig.text(.035,yfig(y)-.015,text,fontsize=9.1,va='center',color=GREY)
    for i,(kind,title) in enumerate([('dyad','A   Different CpGs in a 500 bp tile'),
                                    ('strand','B   Opposite strands at one CpG')]):
        left=.316+.345*i
        ax=fig.add_axes([left,bottom,.297,height])
        body(ax,(-4.05,3.7) if i==0 else (-2.1,7.13),
             [-4,-3,-2,-1,0,1,2,3] if i==0 else [-2,-1,0,1,2,3,4,5,6,7],ylim,True)
        fig.text(left,.793,title,weight='bold',fontsize=11.5)
        ax.set_xlabel('5hmCG slope (percentage points)',labelpad=8,weight='bold')
        for y in [5.44,4.42,3.36,1.56,.525]:
            ax.axhline(y,color=GRID,lw=1.25 if y==3.36 else .65)
        for group,label,y in CASES:
            subset=data[(data.kind==kind)&(data.group==group)].set_index('measure')
            for delta,(metric,name,col,marker) in zip([.18,-.18],ASSAYS):
                r=subset.loc[metric]
                w=(ax.get_xlim()[1]-ax.get_xlim()[0])*.033
                ax.plot([0,r.value],[y+delta,y+delta],color=col,lw=6.2,alpha=.19,solid_capstyle='butt')
                ax.errorbar(r.value,y+delta,xerr=[[r.value-r.lo],[r.hi-r.value]],
                            color=col,marker=marker,capsize=3.1,ms=4.8,lw=1.35)
                ax.text(r.hi+w,y+delta,signed(r.value),ha='left',va='center',fontsize=9.3,
                        weight='bold',color=col)
    fig.text(.035,.055,'Independent controls define losses of ≥20 points or apparent stability within 5 points. Cortex spans P0 to P39 and cerebellum P12 to adulthood.',
             fontsize=9,color=GREY)
    fig.text(.035,.03,'Whiskers are 95% chromosome-jackknife intervals. Tissue, method, age and cell composition differ. The two panels use separate score scales.',
             fontsize=9,color=GREY)
    finish(fig,'tissues')


if __name__=='__main__':main()
