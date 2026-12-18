# investigations/nuclear/timing_figure.py
"""Normal FANS histories, lab effects and the endpoint-matched sensitivity."""
from common import *
from graphics import *
HERE=Path(__file__).resolve().parent
TAB=HERE/'results'
FIG=HERE/'figures'
HI='#126a7c';LO='#b47710'
EARLY='#428dae';ADULT='#92455d'
def plot():
    fig=plt.figure(figsize=(12,8.0))
    gs=fig.add_gridspec(2,2,width_ratios=[1,1.14],hspace=.55,wspace=.3)
    a,b,c,d=[fig.add_subplot(gs[i,j]) for i in [0,1] for j in [0,1]]
    panel(a,'A','Normal granule cells define two histories')
    refs=read(TAB/'lineage_timing_balance.tsv.gz').query("regime=='ctrl8_0.15' and score=='timing' and stratified_by=='ctrl8'")
    refs=refs.set_index('measurement').loc[['ctrl4','ctrl8','ctrl14']]
    for field,color,tag in [('avg_high',HI,'Later-active sites   7,290'),('avg_low',LO,'Earlier-active sites   7,280')]:
        a.plot([10,14,20],np.exp2(refs[field])-.05,color=color,marker='o',label=tag,ms=6)
    a.set_xticks([10,14,20],['P10','P14','P20'])
    a.set_xlim(9,21)
    a.set_xlabel('Age of independent reference')
    a.set_ylabel('H3K27ac ChIP signal (relative)')
    a.set_ylim(0,1)
    a.legend(loc='lower center',fontsize=9,ncol=1)
    reference(a)
    panel(b,'B','Genotype shifts in the ratio of activities')
    x=read(TAB/'strength_effects.tsv.gz')
    source=x.query("panel=='lineage' and method=='ratio' and mark=='ac' and subset.str.startswith('bin')",engine='python').copy()
    source['order']=source.subset.str[3:].astype(int)
    for age,color in [('P12',EARLY),('adult',ADULT)]:
        v=source.loc[source.age==age].sort_values('order')
        assert v.order.tolist()==list(range(1,11))
        b.fill_between(v.order,v.lo,v.hi,color=color,alpha=.12,edgecolor='none')
        b.plot(v.order,v.delta,marker='o',ms=4.3,label=age.capitalize() if age=='adult' else age,color=color)
    b.set_xticks(range(1,11));b.set_xlim(.7,10.3)
    b.set_xlabel('Normal P14 H3K27ac decile within active sites')
    b.set_ylabel('Mutant effect on H3K27ac\nlog₂(later / earlier)')
    b.legend(loc='lower right',ncol=2)
    zero(b);reference(b)
    panel(c,'C','The DNA contrast changes sign with age')
    y=read(TAB/'lineage_timing_libraries.tsv.gz')
    s=y.query("score=='timing' and stratified_by=='ctrl8' and mark=='core_sum'")
    for rank,(age,tag) in enumerate([('P12','P12'),('adult','Adult')]):
        for key,v in enumerate(['control','mutant']):
            u=s[(s.stage==age)&(s.condition==v)].contrast.values
            assert len(u)==4
            groups_with_mean(c,rank*3+key,u,COLORS[v],jit=.22,size=37)
    c.set_xticks([0,1,3,4],['Control','Mutant','Control','Mutant'])
    c.text(.5,-.19,'P12',ha='center',transform=c.get_xaxis_transform())
    c.text(3.5,-.19,'Adult',ha='center',transform=c.get_xaxis_transform())
    c.set_xlim(-.65,4.65)
    c.set_ylim(-13,31)
    c.set_ylabel('Center 5mCG + 5hmCG\nlater − earlier (percentage points)')
    zero(c);reference(c)
    panel(d,'D','Does intermediate activity explain the shift?')
    out=read(TAB/'midpoint_effects.tsv.gz')
    q=out.query("panel=='lineage' and age=='adult' and method=='dna' and strength=='halves' and contrast=='strong_minus_weak'")
    for dx,co,k in [(-.13,'#405875','unweighted'),(.13,'#b56037','development')]:
        p=q[q.adjustment==k].set_index('mark').loc[['core_sum','focal_hmc']]
        d.errorbar(np.arange(2)+dx,p.delta,yerr=[p.delta-p.lo,p.hi-p.delta],fmt='o',color=co,ms=6,capsize=4,
           label='All eligible' if k=='unweighted' else 'P10 and P20 balanced')
    d.set_xticks([0,1],['Combined CG\nat center','5hmCG\ncenter − flank'])
    d.set_ylabel('Difference in adult mutant effect\nhigh − low P14 (percentage points)')
    d.set_xlim(-.5,1.5)
    d.set_ylim(-4.65,3.7)
    d.legend(loc='upper center',ncol=2,fontsize=8.9)
    zero(d);reference(d)
    fig.text(.125,-.010,'A   Geometric means after adding 0.05 and subtracting it after averaging.   B   Each decile compares 729 later with 728 earlier sites.',fontsize=9,color=SOFT)
    fig.text(.125,-.035,'B–D   Ferguson Lab mutant − control contrasts. C shows the library values before subtraction. D compares those contrasts in the upper and lower P14 halves.',fontsize=8.9,color=SOFT)
    fig.text(.125,-.060,'Intervals show model-based 95% limits. H3K27ac has 4 + 4 early and 5 + 5 adult libraries. DNA has four pools per group at each age.',fontsize=9,color=SOFT)
    save(fig,FIG/'timing')
if __name__=='__main__':plot()

