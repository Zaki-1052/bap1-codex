# investigations/em_strands/figure.py
"""Deep adult EM-seq prediction and absolute strand changes on shared positions."""
from common import *
from graphics import *
from matplotlib.ticker import MultipleLocator
from matplotlib.lines import Line2D

HOME=Path(__file__).resolve().parent
T=HOME/'results'
FIG=HOME/'figures'
PAIR=['M1','M2','F1','F2']
AGE=['gain','stable','loss']
FAV='#005e62';OPP='#b15314'
OPTIONS=['gain_KR','gain_neither_noac','gain_Aclow','loss_ac_loss']
NAMES=['Higher H3K4me3\nand RING1B','None of these\nthree changes¹','Lower H3K27ac','Lower H3K27ac']
U='−'


def num(y,k=2):
    return f'{y:+.{k}f}'.replace('-',U)


def evidence():
    e=read(T/'effects.tsv.gz')
    a=e.query("group in @AGE and coverage=='each1' and response=='strand_T' and term=='A'").copy()
    sup=read(T/'support.tsv.gz')
    vals=sup.query("group in @AGE and coverage=='each1'").groupby('group').measured.agg(['min','max'])
    a['min_n']=a.group.map(vals['min']);a['max_n']=a.group.map(vals['max'])
    assert len(a)==9 and a.min_n.min()>0
    for k in AGE:
        r=a[a.group==k].set_index('effect')
        np.testing.assert_allclose(r.loc['mut',PAIR].values.astype(float)-r.loc['ctrl',PAIR].values.astype(float),
              r.loc['mut_minus_ctrl',PAIR].values.astype(float),atol=1.e-8)
    write(a,T/'figure_coefficients.tsv')
    z=read(T/'sides.tsv.gz')
    s=read(T/'sides_observed.tsv.gz')
    wanted=['gain',*OPTIONS]
    f=['ctrl_high','ctrl_low','mut_high','mut_low','high_change','low_change','gap_change','ctrl_gap','mut_gap','mean_change']
    b=z.query("group in @wanted and rule=='all3' and method=='strong' and measure in @f").copy()
    obs=s.query("group in @wanted and rule=='all3' and method=='strong'")
    assert len(obs)==40 and len(b)==50
    for i,row in b.iterrows():
        p=obs[obs.group==row.group]
        assert not p.duplicated(['pair','screen']).any()
        v=p.groupby('pair')[row.measure].mean().loc[PAIR].values
        np.testing.assert_allclose(row[PAIR].to_numpy(float),v,atol=1.e-8)
        np.testing.assert_allclose(v.mean(),row.estimate,atol=1.e-8)
        b.loc[i,'min_n']=int(p.sites.min());b.loc[i,'max_n']=int(p.sites.max())
    write(b,T/'figure_strands.tsv')
    return a.set_index(['group','effect']),b.set_index(['group','measure'])


def points(ax,mid,observed,color,mean=None):
    obs=np.asarray(observed,float)
    x=mid+np.linspace(-.078,.078,len(obs))
    if mean is None:mean=obs.mean()
    for j,(xp,yp) in enumerate(zip(x,obs)):
        ax.scatter(xp,yp,s=31,marker='o' if j<2 else 's',fc=color,ec='white',lw=.54,zorder=5)
    ax.hlines(mean,mid-.107,mid+.107,lw=1.6,color=color,zorder=3)


def slopes(ax,a):
    panel(ax,'A','The sequence association weakens most at normal gains')
    reference(ax)
    for j,g in enumerate(AGE):
        for off,key,c in [(-.15,'ctrl',WT),(.15,'mut',KO)]:
            v=a.loc[g,key]
            points(ax,j+off,v[PAIR],c)
            ax.text(j+off,v[PAIR].max()+.165,f'{v.value:.2f}',fontsize=9.5,
                     ha='center',va='bottom',color=c,fontweight='bold')
        ax.text(j,-.39,'Δ '+num(a.loc[(g,'mut_minus_ctrl'),'value']),ha='center',fontsize=9.5,
                     color=INK,fontweight='bold')
    zero(ax)
    ax.set(xlim=(-.53,2.54),ylim=(-.55,4.95),xticks=range(3),xticklabels=['Normal gain','Stable','Normal loss'],
           ylabel='Strand difference per score SD (points)',yticks=[0,1,2,3,4])
    points_legend(ax,[('Control',WT),('Bap1 mutant',KO)],loc='upper right',columns=1)


def levels(ax,b):
    n=b.loc[('gain','ctrl_high'),'min_n']
    panel(ax,'B','At normal gains, the favored strand loses more')
    reference(ax)
    for j,(key,color) in enumerate([('high',FAV),('low',OPP)]):
        means=[]
        for i,gt in enumerate(['ctrl','mut']):
            row=b.loc['gain',gt+'_'+key]
            points(ax,i,row[PAIR],color)
            means.append(row.estimate)
            ax.text(i+(-.12 if i==0 else .12),row.estimate,f'{row.estimate:.2f}',ha='right' if i==0 else 'left',
                    va='center',fontsize=9.6,color=color,fontweight='bold')
        ax.plot([.10,.90],np.interp([.10,.90],[0,1],means),lw=1.75,c=color)
        ax.text(.5,np.mean(means)+.45,num(means[1]-means[0]),c=color,
              ha='center',va='bottom',fontsize=9.6,fontweight='bold')
    ax.set(xlim=(-.39,1.39),ylim=(66.25,79.7),yticks=[68,70,72,74,76,78],xticks=[0,1],
           xticklabels=['Adult control','Adult Bap1 mutant'],ylabel='Modified CG on each strand (%)')
    line_legend(ax,[('Favored',FAV),('Opposite',OPP)],loc='upper right',columns=2,fontsize=9)
    ax.text(.5,.04,f'≥{n:,.0f} CpGs with a strong preference',transform=ax.transAxes,
        ha='center',color=SOFT,fontsize=8.7)


def groups(ax,b):
    panel(ax,'C','The two strands can move closer together as modification falls or rises')
    reference(ax);zero(ax)
    ax.axvline(2.5,color='#bac7d2',lw=.9)
    ax.axvspan(2.5,3.54,color='#f3f6fa',zorder=-2)
    for j,g in enumerate(OPTIONS):
        for tag,offset,c in [('high',-.175,FAV),('low',.175,OPP)]:
            row=b.loc[g,tag+'_change']
            mid=j+offset
            points(ax,mid,row[PAIR],c)
            ax.vlines(mid,row.pool_lo,row.pool_hi,lw=1.45,color=c,zorder=4)
            ht=max(row.pool_hi,row[PAIR].max())+.87
            if row.estimate<0:ht=min(row.pool_lo,row[PAIR].min())-.87
            if j==1:ht= -1.55 if tag=='low' else -5.1
            if j==3:ht=min(row.pool_lo,row[PAIR].min())-.92
            ax.text(mid,ht,num(row.estimate),ha='center',va='bottom' if row.estimate>=0 and j==2 else 'top',
                    fontsize=9.2,fontweight='bold',color=c)
        gap=b.loc[g,'gap_change']
        ax.text(j,21.0,'Δ gap '+num(gap.estimate),fontsize=9.4,ha='center',color=INK,fontweight='bold')
    lbl=[m+f'\n≥{int(b.loc[(k,"gap_change"),"min_n"]):,} CpGs' for k,m in zip(OPTIONS,NAMES)]
    ax.set(xlim=(-.54,3.54),ylim=(-19,27.5),xticks=range(4),xticklabels=lbl,
           yticks=[-15,-10,-5,0,5,10,15,20],ylabel='Mutant − control (points)')
    ax.text(1.,24.9,'Regions of normal gain',ha='center',fontsize=10.0,color=SOFT,fontweight='bold')
    ax.text(3.,24.9,'Regions of normal loss',ha='center',fontsize=10.0,color=SOFT,fontweight='bold')


def main():
    a,b=evidence()
    fig=plt.figure(figsize=(11.7,8.3))
    gs=fig.add_gridspec(2,2,height_ratios=[1,1.1],left=.087,right=.976,top=.861,bottom=.18,wspace=.255,hspace=.43)
    fig.text(.04,.963,'Bap1 loss reduces the difference between strands at sites of normal CG gain',
             fontsize=16.3,fontweight='bold',color=INK)
    fig.text(.04,.922,'Adult cerebellar EM-seq    •    4 pools per genotype    •    Separate controls define a rise or fall of ≥20 points, or stability within 5 points',
             fontsize=10.5,color=SOFT)
    slopes(fig.add_subplot(gs[0,0]),a)
    levels(fig.add_subplot(gs[0,1]),b)
    groups(fig.add_subplot(gs[1,:]),b)
    fig.text(.04,.073,'Circles show male pools and squares female pools. Within each sex batch 1 is on the left. C shows four matched differences and their 95% t interval.',fontsize=8.6,color=SOFT)
    fig.text(.04,.049,'A uses the continuous DNMT3A preference score. B and C require a preference difference ≥2 SD and ≥3 observations on each strand in all eight pools.',fontsize=8.6,color=SOFT)
    fig.text(.04,.025,'¹ No increase screen met for H3K4me3 or RING1B, and no H3K27ac decrease screen met. The first and third groups exclude their overlap. Counts are minima across screens.',fontsize=8.6,color=SOFT)
    save(fig,FIG/'strand_change')


if __name__=='__main__':main()
