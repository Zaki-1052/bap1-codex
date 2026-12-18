# investigations/ring_dna/figure.py
"""Show absolute levels, distributions, the other peaks, and the adjusted contrast."""
from common import *
from graphics import *
from matplotlib.patches import Patch
from scipy.stats import rankdata

HERE=Path(__file__).resolve().parent
TAB=HERE/'results'
F=HERE/'figures'
G=['both_active','both_other','ub_active','ub_other']
NAMES=['Both gain\nAc peak','Both gain\nNo Ac peak','Ub gain only¹\nAc peak','Ub gain only¹\nNo Ac peak']
CLASSES=['Ac peak','No Ac peak']
BLUE='#215f90'
OCHRE='#ae520d'
PALETTE=[OCHRE,BLUE]
MISS='#e4e8ed'


def subset():
    x=read(TAB/'group_interaction.tsv.gz')
    x=x.query("panel=='ub' and region=='core' and spec=='main' and metric=='mean'")
    assert len(x)==27
    r=read(TAB/'group_summits.tsv.gz').query("panel=='ub'")
    assert r.groupby('group').size().loc[G].tolist()==[100,384,2946,1473]
    scores=read(TAB/'paired_weights.tsv.gz').query("panel=='ub' and outcome=='core_adult_total_d'")
    return x,r,scores


def levels(ax,study):
    labels=BIO=qc_samples()
    n=study[study.mark.eq('total')].set_index('group')
    groups=['P12 Ctrl','P12 Mut','Adult Ctrl','Adult Mut']
    for j in range(4):
        idx=labels.iloc[4*j:4*j+4]
        a=n.loc[G[0],idx.sample_id].values.astype(float)
        b=n.loc[G[1],idx.sample_id].values.astype(float)
        np.testing.assert_allclose(a-b,n.loc['ac_gap_both',idx.sample_id].values.astype(float),atol=1.e-6)
        for k in range(4):
            offset=(k-1.5)*.029
            ax.plot([j-.15+offset,j+.15+offset],[a[k],b[k]],color='#a5b0bc',lw=.85,zorder=2)
        for k,vals in enumerate([a,b]):
            groups_with_mean(ax,j-.15+k*.30,vals,PALETTE[k],jit=.0435,size=25)
        ax.text(j,43.8,f'{(a-b).mean():+.1f}'.replace('-','−'),ha='center',va='top',fontsize=9,weight='bold')
    ax.set_xlim(-.5,3.5);ax.set_ylim(0,45)
    ax.set_xticks(np.arange(4),groups)
    ax.set_ylabel('Modified CG at dual gains (%)')
    ax.axvline(1.5,lw=.8,color=GRID)
    reference(ax)
    points_legend(ax,list(zip(['Ac peak (100)','No Ac peak (384)'],PALETTE)),loc='lower left',columns=2)
    panel(ax,'A','The adult gap narrows')


def quantiles(ax,study):
    for i,k in enumerate(G):
        a=study[study.group.eq(k)]
        for j,(m,c) in enumerate([('mc',MC),('hmc',HMC),('total',TOTAL)]):
            y=a[a.mark.eq(m)].iloc[0]
            h=i+(j-1)*.22
            ax.plot([h,h],[y.adult_chr_lo,y.adult_chr_hi],lw=1.55,color=c)
            ax.scatter(h,y.adult,fc=c,s=34,lw=.7,ec='white',zorder=4)
    ax.axvline(1.5,lw=.8,color=GRID)
    ax.set_xlim(-.52,3.53);ax.set_ylim(-8,14.8)
    ax.set_xticks(np.arange(4),NAMES,fontsize=8.4)
    ax.set_ylabel('Mutant − control (points)')
    reference(ax);zero(ax)
    points_legend(ax,[('5mCG',MC),('5hmCG',HMC),('Total',TOTAL)],loc='upper right',columns=3)
    panel(ax,'B','5mCG carries most of the difference')


def distribution(ax,summits):
    for j,k in enumerate(G[:2]):
        records=summits[summits.group.eq(k)]
        values=records.total_adult_mut-records.total_adult_ctrl
        x=np.r_[-100,np.sort(values),100]
        y=100*np.r_[0,np.arange(1,len(values)+1)/len(values),1]
        ax.step(x,y,where='post',color=PALETTE[j],label=CLASSES[j])
    ax.axvline(0,color=SOFT,lw=.8,ls='--')
    ax.axhline(50,color=SOFT,lw=.65,ls=':')
    ax.set_xlim(-55,55);ax.set_ylim(0,102)
    ax.set_xticks([-50,-25,0,25,50])
    ax.set_xlabel('Adult shift in total modified CG (points)')
    ax.set_ylabel('Cumulative share of summits (%)')
    ax.set_yticks([0,25,50,75,100])
    reference(ax)
    points_legend(ax,list(zip(CLASSES,PALETTE)),loc='lower right',columns=1)
    panel(ax,'C','Responses vary among dual gains')


def adjusted(ax,scores):
    models=['unweighted','DNA','ub','initial_DNA','joint']
    labels=['Unadjusted','Control DNA','Ub and context','Starting states','Add other changes']
    ax.axvline(0,lw=.8,color=SOFT,ls='--')
    for i,name in enumerate(models):
        r=scores[(scores.comparison=='all_ring')&(scores.model==name)].iloc[0]
        ax.plot([r.lo,r.hi],[-i,-i],lw=1.4,color=INK)
        ax.scatter(r.estimate,-i,fc=INK,s=40,lw=.7,ec='white',zorder=3)
        ax.text(.31,-i,f'{r.estimate:.2f}'.replace('-','−'),ha='left',va='center',fontsize=9)
    ax.set_ylim(-4.55,.55);ax.set_xlim(-7.5,1.45)
    ax.set_yticks(-np.arange(5),labels,fontsize=8.6);ax.tick_params(axis='y',length=0)
    ax.set_xticks([-6,-4,-2,0])
    ax.set_axisbelow(True);ax.grid(axis='x',lw=.5,color=GRID)
    ax.spines['left'].set_visible(False)
    ax.set_xlabel('Extra shift with RING1B gain (points)')
    panel(ax,'D','The RING1B contrast after matching')


def main():
    x,r,z=subset()
    a=read(TAB/'activity_risks.tsv.gz')
    a=a.query("panel=='ub' and category=='group' and sensitivity=='all' and activity in ['control_ac','no_control_ac'] and "
              "event in ['total_down_both5','total_up_both5'] and ring in ['gain','other']")
    assert len(a)==8
    fig=plt.figure(figsize=(11.85,8.35))
    gs=fig.add_gridspec(2,2,left=.09,right=.975,top=.868,bottom=.185,wspace=.53,hspace=.53)
    ax=[fig.add_subplot(gs[i,j]) for i in range(2) for j in range(2)]
    levels(ax[0],x);quantiles(ax[1],x);distribution(ax[2],r);adjusted(ax[3],z)
    fig.text(.03,.964,'At sites that gain both H2AK119ub and RING1B, chromatin activity separates opposite DNA responses',
             fontsize=13.3,weight='bold')
    fig.text(.03,.928,'Mouse cerebellum   /   adult H2AK119ub gain summits   /   401 bp   /   4 DNA pools per genotype and stage',color=SOFT)
    fig.text(.03,.100,'Ac denotes an adult control H3K27ac peak. In A, lines connect the two site means of each library. Labels show the difference in points.',fontsize=9)
    fig.text(.03,.073,'¹ Ub gain only denotes tested RING1B peaks below the differential cutoff. The two comparison sets contain 2,946 and 1,473 sites.',fontsize=9)
    fig.text(.03,.046,'B and D show 95% chromosome intervals. D compares 484 dual gains with 4,419 below cutoff using separate pools to balance control DNA.',fontsize=9)
    fig.text(.03,.019,'C includes every summit. A gain above five points in each adult batch occurs at 34/100 and 16/384 sites. Losses occur at 4/100 and 118/384.',fontsize=9)
    save(fig,F/'dual_gains')


if __name__=='__main__':main()
