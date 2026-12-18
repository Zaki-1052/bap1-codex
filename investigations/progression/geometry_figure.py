# investigations/progression/geometry_figure.py
"""Independent age contrasts and the later genotype difference at shared intervals."""
from data import *
from graphics import *

B1='#18608a'
B2='#bb5536'
COLORS={1:B1,2:B2}
ENDPOINTS={'share':'5hmCG share','total':'5mCG + 5hmCG'}


def make_bins():
    frames=[]
    for region in ['grid','genes','long']:
        for metric in ENDPOINTS:
            d=read(TAB/f'{region}_{metric}.tsv.gz')
            # The rank and the outcome are measured in different adult controls.
            for held in [1,2]:
                other=d.ac+np.array([.5,-.5])[held-1]*d.ctrl_batch
                test=d[f'B{held}']
                age=other-d.yc
                group=pd.qcut(age,20,labels=False)
                frame=pd.DataFrame(dict(contrast=age,delta=test,group=group+1,chrom=d.chrom))
                summary=frame.groupby('group').agg(age=('contrast','mean'),observed=('delta','mean'),
                                n=('chrom','size'),q10=('delta',lambda v:v.quantile(.10)),
                                q90=('delta',lambda v:v.quantile(.90))).reset_index()
                assert summary.n.sum()==len(d)
                frames.append(summary.assign(test_batch=held,panel=region,metric=metric))
    z=pd.concat(frames,ignore_index=True)
    write(z,TAB/'split_bands.tsv',float_format='%.10g')
    return z


def main():
    b=make_bins()
    x=read(TAB/'holdout_accuracy.tsv')
    fig,a=plt.subplots(2,2,figsize=(11.7,8.5))
    fig.subplots_adjust(left=.098,bottom=.195,right=.98,top=.83,wspace=.47,hspace=.62)
    fig.text(.013,.962,'Maturation better predicts the 5hmCG share than the sum of both forms',fontsize=15,fontweight='bold')
    fig.text(.013,.914,'Control age differences come from P12 and one adult batch. The mutant effect is measured in the other adult batch.',color=SOFT)
    points_legend(a[0,0],[('Test in adult batch 1',B1),('Test in adult batch 2',B2)],loc='lower left',columns=2,
           bbox_to_anchor=(-.06,1.125),borderaxespad=0.)
    for j,key in enumerate(ENDPOINTS):
        ax=a[0,j]
        u=b.loc[b.panel.eq('grid')&b.metric.eq(key)]
        n=int(u[u.test_batch.eq(1)].n.sum())
        panel(ax,'AB'[j],f'{ENDPOINTS[key]}  ·  {n:,} regions of 25 kb')
        reference(ax);zero(ax)
        ax.axvline(0,color=GRID,lw=.8)
        for k,v in u.groupby('test_batch'):
            ax.plot(v.age,v.observed,color=COLORS[k],lw=1.4,marker='o',ms=4,mec='white',mew=.4)
        ax.set_xlabel('Control adult − P12 (percentage points)')
        ax.set_ylabel('Adult mutant − control (points)')
        ax.set_ylim(-5.35,2.15)
        assert u.observed.between(*ax.get_ylim()).all()
    # Show predictions in the two different genomic units, separating shared models.
    labels={'maturation':'Age difference','earlier':'Early genotype',
           'joint_independent':'Both differences','chemistry':'Adult levels',
           'chemistry_dev':'Both control ages','chemistry_plus':'Ages + early effect'}
    for k,pop in enumerate(['grid','genes']):
        ax=a[1,k]
        panel(ax,'CD'[k],'Prediction in '+('25 kb regions' if pop=='grid' else 'gene bodies'))
        ax.grid(axis='x',color=GRID,lw=.6)
        ax.set_axisbelow(True)
        ax.axvline(0,color=SOFT,lw=.8)
        q=x[x.panel.eq(pop)]
        for j,(m,lab) in enumerate(ENDPOINTS.items()):
            df=q[q.metric.eq(m)].pivot(index='model',columns='test_batch',values='q2').loc[list(labels)]
            y=np.arange(len(labels))+(j-.5)*.32
            for r,(lo,hi) in enumerate(df.to_numpy()):
                ax.plot([lo,hi],[y[r],y[r]],color=[HMC,TOTAL][j],lw=1.9)
            for h in [1,2]:
                ax.scatter(df[h],y,s=29,marker=['o','s'][h-1],fc=[HMC,TOTAL][j] if h==1 else 'white',ec=[HMC,TOTAL][j],
                         linewidth=.95,zorder=4)
        ax.set_yticks(np.arange(6),list(labels.values()),fontsize=8.7)
        ax.set_ylim(5.65,-.7)
        ax.set_xlim(-.025,.56)
        ax.set_xlabel('Held-out variance explained (Q²)')
        ax.axhline(2.5,color=GRID,lw=.8)
    fig.legend(handles=[Line2D([],[],c=HMC,label='5hmCG share'),Line2D([],[],c=TOTAL,label='5mCG + 5hmCG'),
                        Line2D([],[],color=SOFT,marker='o',ls='',label='Test in batch 1'),
                        Line2D([],[],color=SOFT,marker='s',mfc='white',ls='',label='Test in batch 2')],
               loc='lower center',ncols=4,bbox_to_anchor=(.5,.093),frameon=False)
    fig.text(.013,.074,'A–B   Each point averages 5% of the regions. Each adult batch has two control and two mutant pools. The plotted relationships use different controls.',fontsize=8.8,color=SOFT)
    fig.text(.013,.051,'C–D   Each model holds out a chromosome and an adult batch. The last three rows include a second chemical measurement. Lines connect the two tests.',fontsize=8.8,color=SOFT)
    fig.text(.013,.028,'D   The sum covers 17,635 coding gene bodies. Share requires ≥20% classified modification in every pool, leaving 16,658 genes. All models include an intercept.',fontsize=8.8,color=SOFT)
    save(fig,HERE/'figures'/'normal_and_early')

if __name__=='__main__':main()
