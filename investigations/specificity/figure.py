# investigations/specificity/figure.py
"""Show collection-swapped ranking, independent measurements and matched population effects."""
from prepare import *
from graphics import *
FIG=HOME/'figures'
CL1='#096d75';CL2='#a54b44';DARK='#353854';SOFTGRAY='#8294a5'

def draw():
    x=read(TAB/'split_effects.tsv').query("reference=='lineage' and width==401 and min_signal==10")
    support=read(TAB/'split_support.tsv').query("reference=='lineage' and width==401 and min_signal==10")
    y=read(TAB/'overlap_effects.tsv').query("reference=='small' and train_batch==0")
    fig=plt.figure(figsize=(11.4,8.1))
    gs=fig.add_gridspec(2,2,width_ratios=[1.,1.03],height_ratios=[1,1],wspace=.45,hspace=.50)
    a,b,c,d=[fig.add_subplot(gs[i,j]) for i in [0,1] for j in [0,1]]
    labels=['Lower','2','3','4','5','6','7','8','9','Higher']
    for ax in [a,b,c]:
        zero(ax);reference(ax);ax.set_xticks(np.arange(1,11),labels,fontsize=8.8)
        ax.set_xlim(.6,10.4)
        ax.set_xlabel("ATAC change decile in the ranking set")
    panel(a,"A","The other ATAC collection retains the gradient")
    panel(b,"B","5hmCG shifts in opposite directions")
    panel(c,"C","The spatial contrast is much larger in adults")
    panel(d,"D","The contrast after matching")
    agecolors=[WT,KO]
    for k,train in enumerate(sorted(x.train.unique())):
        data=x.loc[x.train.eq(train)]
        t=data[data.outcome.eq("spatial_h")].sort_values('decile')
        n=support[support.train.eq(train)].n.iloc[0]
        assert len(t)==10 and t.n.sum()==n
        u=t.decile.to_numpy()
        off=(2*k-1)*.045
        label=f"Rank in {['March','July'][k]} ({n:,} sites)"
        a.plot(u+off,t.holdout,color=[CL1,CL2][k],marker=['o','s'][k],ms=4,label=label)
        for z,clr,note in [('core_h',HMC,'Center'),('flank_h',MC,'Flanks')]:
            ss=data[data.outcome.eq(z)].sort_values("decile")
            b.plot(u+off,ss.delta,color=clr,marker=['o','s'][k],ms=4,ls=['-','--'][k],
                   label=note if k==0 else None,lw=1.7)
            b.fill_between(u+off,ss.lo.to_numpy(),ss.hi.to_numpy(),color=clr,alpha=.12)
        c.plot(u+off,t.early,color=WT,ls=['-','--'][k],marker=['o','s'][k],ms=3.8,label='P12' if k==0 else None)
        c.plot(u+off,t.delta,color=KO,ls=['-','--'][k],marker=['o','s'][k],ms=3.8,label='Adult' if k==0 else None)
    a.legend(loc='upper left',fontsize=8.7)
    b.legend(loc='upper right',fontsize=8.8)
    c.legend(loc='upper right',fontsize=8.8)
    a.set_ylabel("Held-out ATAC change (log₂)")
    b.set_ylabel("Mutant − control 5hmCG (pp)")
    c.set_ylabel("5hmCG change, center − flanks (pp)")
    d.axvline(0,c=SOFT,lw=.9,ls=':')
    d.grid(axis='y',color=GRID,lw=.65)
    d.set_axisbelow(True)
    keys=['sequence_ATAC','preexisting','also_match_ub','also_match_ac','also_match_response']
    for j,(case,cl,tag) in enumerate([('loss',KO,'Lower ATAC'),('gain',WT,'Higher ATAC')]):
        t=y[(y.outcome=='spatial_h')&(y.case==case)].set_index('model').loc[keys]
        yy=np.arange(len(t))+(2*j-1)*.13
        d.errorbar(t.difference,yy,
               xerr=np.stack([t.difference-t.lo,t.hi-t.difference]),fmt='o',capsize=2.3,color=cl,lw=1.2,
               label=tag,ms=5.4)
    d.set_yticks(range(5),["Sequence, ATAC","Baseline panel","Panel + ΔUb","Panel + Δac","Panel + all 3 Δ"])
    d.tick_params(axis='y',length=0)
    d.set_xlim(-3.65,6.7);d.set_ylim(5.22,-.5)
    d.legend(fontsize=8.5,loc="lower right",handletextpad=.15,ncols=2,columnspacing=.6)
    d.set_xlabel("Excess spatial 5hmCG contrast (pp)")
    fig.suptitle("The spatial 5hmCG change tracks accessibility in both ATAC collections",
                 x=-.009,y=1.015,fontsize=15,ha='left',fontweight='bold')
    fig.text(-.009,.956,"A–C   At reference sites from Sarropoulos et al., rank with three control and three mutant ATAC libraries. Test with the other six.",fontsize=9,color=SOFT)
    fig.text(-.009,.928,"Solid and dashed lines use the two rankings. The same four evoC libraries per genotype and age supply both sets of DNA estimates.",fontsize=9,color=SOFT)
    fig.text(-.009,.01,"D   In the original ATAC peak set, compare changes with 24,194 sites with small ATAC estimates. Each row reweights the groups separately.",fontsize=8.8,color=SOFT)
    fig.text(-.009,-.017,"Ub = H2AK119ub, ac = H3K27ac. The third change is H3K27me3. Shading and bars represent 95% library intervals. pp = percentage points.",fontsize=8.8,color=SOFT)
    save(fig,FIG/"specificity")
if __name__=='__main__':draw()
