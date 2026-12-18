# investigations/dyads/plots.py
"""Illustrate how selection, local control levels and shared reads affect a same-site comparison."""
from common import *
from graphics import *
from matplotlib.patches import Patch
from matplotlib.ticker import PercentFormatter
from matplotlib.lines import Line2D

HERE=Path(__file__).resolve().parent
TAB=HERE/'results'
FIG=HERE/'figures'
CORE='#b34728'
FLANK='#2c6397'
MONO='#778391'
OLD='#687c8b'
SHARED='#9b5c31'
LABELS=['0–10','10–25','25–50','50–75','75–90','90–100']
COHORT=[('core','Center',CORE),('flank','Flanks',FLANK)]


def setup(title,subtitle):
    fig,axes=plt.subplots(2,2,figsize=(12.4,8.25))
    fig.subplots_adjust(top=.856,bottom=.155,left=.081,right=.982,hspace=.57,wspace=.29)
    fig.text(.02,.96,title,weight='bold',size=16.9)
    fig.text(.02,.92,subtitle,size=10.5,color=SOFT)
    for a in axes.flat:reference(a)
    return fig,axes.flat


def location():
    fig,(a,b,c,d)=setup('Starting CG levels help explain the change of sign in 5hmCG',
                  'Adult mutant minus control   /   3,782 sites with lower accessibility   /   Four DNA pools per genotype')
    q=read(TAB/'distance_summary.tsv.gz').query("panel=='atac_loss' and mask=='wide' and mode=='locus'")
    q=q[(q.hi<=2000)&~q.band.isin(['core','flank'])].sort_values('lo')
    panel(a,'A','Position relative to the ATAC summit')
    x=(q.lo+q.hi)/2
    a.axvspan(0,200,color=CORE,alpha=.09,lw=0)
    a.axvspan(500,2000,color=FLANK,alpha=.075,lw=0)
    zero(a)
    for key,color in [('M',MC),('H',HMC),('S',INK)]:
        y=q[key].to_numpy()
        a.fill_between(x,q[key+'_lo'],q[key+'_hi'],color=color,alpha=.14,lw=0)
        a.plot(x,y,'o-',color=color,ms=4.4)
    line_legend(a,[('5mCG',MC),('5hmCG',HMC),('Sum',INK)],columns=3,loc='upper right',fontsize=8.8)
    a.set_ylim(-4.5,16.2);a.set_xlim(0,2000)
    a.set_xlabel('Distance from summit (bp, pooled sides)')
    a.set_ylabel('DNA change (percentage points)')
    a.set_xticks([0,200,500,1000,1500,2000])
    panel(b,'B','Where the two windows start in controls')
    p=read(TAB/'baseline_summary.tsv').query("panel=='atac_loss' and weighting=='locus'")
    panel(c,'C','5hmCG change at comparable starting levels')
    x=np.arange(6)
    for j,(key,label,color) in enumerate(COHORT):
        z=p[p.window==key].sort_values('low')
        assert np.isclose(z.weight.sum(),3782)
        b.bar(x+(j-.5)*.37,z.weight/z.weight.sum()*100,width=.34,color=color,label=label)
        c.errorbar(x+(j-.5)*.11,z.H,np.stack([z.H-z.H_lo,z.H_hi-z.H]),color=color,lw=1.4,
                     capsize=2.0,fmt='o-',ms=4.5,label=label)
    b.set_ylim(0,64)
    b.yaxis.set_major_formatter(PercentFormatter())
    b.set_ylabel('Share of CpGs, equal weight per peak')
    b.legend(loc='upper center',ncols=2,columnspacing=1.2,fontsize=9)
    for ax in [b,c]:
        ax.set_xticks(x,LABELS,fontsize=8.7)
        ax.set_xlabel('5mCG + 5hmCG in separate control pools (%)')
    zero(c)
    c.set_ylabel('5hmCG change (percentage points)');c.set_ylim(-10.5,13.7)
    c.legend(loc='lower left',ncols=2,columnspacing=1.1,fontsize=9)
    panel(d,'D','Give both windows the same starting distribution')
    t=read(TAB/'matched_splits.tsv.gz').query("panel=='atac_loss' and metric=='H' and minimum==10 and rule in ['raw','S1']")
    labels=['Observed','Common\nsupport','Like center','Like flanks']
    x=np.arange(len(labels))
    for i,(rule,target) in enumerate([('raw','overlap'),('S1','overlap'),('S1','core'),('S1','flank')]):
        z=t[(t.rule==rule)&(t.distribution==target)]
        assert len(z)==4
        for j,(key,label,color) in enumerate(COHORT):
            groups_with_mean(d,i+(j-.5)*.34,z[key],color,jit=.081,size=33)
    zero(d);d.set_ylabel('5hmCG change (percentage points)');d.set_ylim(-4.8,7.9);d.set_xticks(x,labels)
    d.set_xlabel('Distribution used for the comparison')
    points_legend(d,[(v,c) for _,v,c in COHORT],columns=2,loc='upper right')
    fig.text(.02,.055,'Center covers ±200 bp. Flanks span 501–2,000 bp. A uses a wider artifact mask and 3,003–3,622 sites per band with a common CpG.',color=SOFT,fontsize=9)
    fig.text(.02,.029,'A shows 95% intervals over four pool pairs. C shows chromosome intervals. D shows four overlapping control splits and their mean.',color=SOFT,fontsize=9)
    save(fig,FIG/'starting_levels')


def counting():
    fig,(a,b,c,d)=setup('What changes at the same CpG in different DNA pools?',
               'Adult mutant minus control   /   5mCG and 5hmCG are mutually exclusive on each classified cytosine call')
    rank=read(TAB/'rank_summary.tsv')
    panel(a,'A','Rank CpGs by 5mCG change within each region')
    groups=['genes','ub_gain','frank_Late','atac_loss']
    labels=['Genes','H2AK119ub\ngains','Late activity\nreference','ATAC\nlosses']
    x=np.arange(4);tick=[]
    for j,key in enumerate(groups):
        z=rank[(rank.panel==key)&rank.window.isin(['core','body'])&rank['sort'].eq('M')]
        assert len(z)==2 and len(z.n.unique())==1
        tick.append(labels[j]+'\n'+format(z.n.iloc[0],','))
        for i,(col,color) in enumerate([('within_H',SHARED),('H',HMC)]):
            offset=j+.29*(i-.5)
            a.bar(offset,z[col].mean(),width=.25,color=color,alpha=.60,lw=0)
            a.scatter([offset-.054,offset+.054],z[col],s=24,color=color,edgecolor='white',linewidth=.5,zorder=4)
    zero(a);a.set_xticks(x,tick,fontsize=8.6)
    a.set_ylabel('Top − bottom quarter of CpGs\n5hmCG change (points)')
    a.set_ylim(-12,4.6)
    a.legend(handles=[Patch(facecolor=SHARED,label='Same pools'),Patch(facecolor=HMC,label='Other batch')],loc='lower right',fontsize=8.9)
    vals=read(HERE.parent/'counts/results/site_results.tsv').query("support=='min2'").pivot(index=['panel','window','n'],columns='metric',values='value').reset_index()
    panel(b,'B','Remove the sampling effect of shared reads')
    for i,(key,color,lab) in enumerate([('shared',SHARED,'Shared'),('corrected',MC,'Corrected'),('cross',HMC,'Disjoint')]):
        z=vals[vals.window.isin(['core','body'])].set_index('panel').loc[groups]
        b.bar(x+.25*(i-1),z[key],width=.215,color=color,label=lab)
    zero(b);b.legend(ncols=3,loc='upper left',fontsize=8.4,columnspacing=.8,handlelength=1.3)
    b.set_xticks(x,[name+'\n'+format(n,',') for name,n in zip(labels,z.n)],fontsize=8.6)
    b.set_ylabel('Mean product of changes\n(squared percentage points)')
    b.set_ylim(-34,96)
    panel(c,'C','How much is shared across genomic scales?')
    t=read(TAB/'fractions_products.tsv.gz').query("panel=='grid' and series=='dyad_weighted' and split=='adult_batch'").set_index('component')
    scale=['to_25000','to_5000','to_1000','to_200','to_site']
    colors=[INK,'#2c628e','#2a8b8e','#85bca0','#dbb374']
    start=np.zeros(4)
    colnames=['M2','H2','S2','MH']
    y=np.arange(4)
    parts=[]
    for idx,(k,color) in enumerate(zip(scale,colors)):
        new=100*t.loc[k,colnames].to_numpy(float)/t.loc['across',colnames].to_numpy(float)
        assert np.all(new>0)
        c.barh(y,new,left=start,color=color,height=.64)
        for j,n in enumerate(new):
            if n>=8:c.text(start[j]+n/2,j,f'{n:.0f}',color='white' if idx<3 else INK,fontweight='bold',fontsize=8.6,ha='center',va='center')
        start+=new
        parts.append(dict(scale=k,**dict(zip(colnames,new))))
    write(pd.DataFrame(parts),TAB/'scale_plot.tsv',float_format='%.9g')
    np.testing.assert_allclose(start,100)
    c.set_xlim(0,100);c.invert_yaxis();c.grid(False)
    c.set_yticks(y,['5mCG','5hmCG','Sum','Opposition'])
    c.set_xlabel('Share of cross-batch variation or covariance (%)')
    c.legend(handles=[Patch(facecolor=color,label=nm) for color,nm in zip(colors,['25 kb','5 kb','1 kb','200 bp','CpG'])],
        ncols=5,loc='lower left',bbox_to_anchor=(-.01,-.40),fontsize=8.4,columnspacing=.84,handlelength=1.)
    panel(d,'D','Within 200 bp of another CpG in the same flank')
    u=read(TAB/'nearby_splits.tsv.gz')
    keep=['atac_loss','ac_loss','ub_gain','frank_Late','atac_gain','ring_gain']
    xx=np.arange(6)
    for j,key in enumerate(keep):
        z=u[(u.panel==key)&(u.rule=='near200')&(u.window=='flank')&(u.metric=='adult_S')&u.pair.str.startswith('batch')]
        assert len(z)==2
        for row in z.itertuples():
            l=int(row.pair[-1])-1
            d.errorbar(j+.21*(l-.5),row.value,[[row.value-row.lo],[row.hi-row.value]],fmt='o',ms=4.8,lw=1.3,color=[WT,KO][l],capsize=2)
    d.set_xticks(xx,['ATAC\nloss','H3K27ac\nloss','H2Aub\ngain','Late\nactivity','ATAC\ngain','RING1B\ngain'],fontsize=8.4)
    d.set_ylabel('High − low control 5hmCG share\nChange in all modified CG (points)')
    d.set_ylim(-1.75,4.5);zero(d)
    points_legend(d,[('Test batch 1',WT),('Test batch 2',KO)],columns=2,loc='upper right',fontsize=8.4)
    fig.text(.02,.027,'Numbers are regions. A compares two batch assignments. B requires depth ≥2 in every adult library. C uses 17,586,817 fixed-grid CpGs.',fontsize=8.9,color=SOFT)
    fig.text(.02,.002,'D uses pairs with similar total modification in separate controls. Lines show 95% chromosome intervals, conditional on each pair of pools per genotype.',fontsize=8.9,color=SOFT)
    save(fig,FIG/'same_cpg')


if __name__=='__main__':
    location()
    counting()
