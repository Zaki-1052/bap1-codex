# investigations/asymmetry/figure.py
"""Resolve direction and precision separately from prediction across adjacent windows."""
from common import *
from graphics import *

HERE=Path(__file__).resolve().parent
TAB=HERE/'results'
FIG=HERE/'figures'
TINT={'ub':'#9e4144','ac':'#146d92','z':'#b07711','atac':'#497861'}
TITLE={'ub':'H2AK119ub','ac':'H3K27ac','z':'H2A.Z','atac':'ATAC'}
BANDS=['0–0.4','0.2–0.8','0.5–2','2–5','5–12.5','12.5–50']
N=[106085,133651,177983,180251,177762,163626]

def draw():
    raw=read(TAB/'panel.tsv').query("reference=='lineage'")
    s=read(TAB/'balanced.tsv').query("model=='baseline_DNA' and selector=='ub'")
    assert s.supported.all() and list(raw[raw.assay=='ub'].n)==N
    pred=read(TAB/'grid_prediction.tsv.gz').query("model=='adjusted'")
    fig=plt.figure(figsize=(12.8,8.3))
    grid=fig.add_gridspec(2,6,height_ratios=[1.,.92],wspace=.95,hspace=.63)
    a,b=fig.add_subplot(grid[0,:3]),fig.add_subplot(grid[0,3:])
    rest=[fig.add_subplot(grid[1,i:i+2]) for i in [0,2,4]]
    for ax in (a,b,*rest):reference(ax);zero(ax)
    x=np.arange(6)
    for ax in [a,b]:
        ax.set_xticks(x,BANDS,fontsize=9)
        ax.set_xlim(-.4,5.4)
        ax.set_xlabel('Distance on each side of the reference center (kb)',labelpad=6)
    panel(a,'A','Can the assay locate the larger change?')
    a.set_ylabel('Correlation between library splits')
    for key,style in zip(['ub','ac','z','atac'],['o','s','D','^']):
        y=raw[raw.assay==key].sort_values('band')
        a.plot(x,y.split_r,marker=style,color=TINT[key],lw=1.7,ms=5)
    a.set_ylim(-.04,1.0)
    line_legend(a,[(TITLE[k],TINT[k]) for k in ['ub','ac','z','atac']],loc='upper left',columns=2)
    panel(b,'B','Higher minus lower H2AK119ub change')
    b.set_ylabel('Difference in mutant effect\n(percentage points)')
    for k,off in zip(['mc','hmc','sum'],[-.18,0,.18]):
        data=s[s.outcome==k].pivot(index='band',columns=['chip_split','dna_test'],values='effect').to_numpy()
        assert data.shape==(6,4)
        mu=data.mean(1)
        b.vlines(x+off,data.min(1),data.max(1),color=COLORS[k],lw=1.3)
        b.scatter(x+off,mu,color=COLORS[k],s=32,zorder=4)
    b.set_ylim(-.41,1.29)
    points_legend(b,[(LABEL[k],COLORS[k]) for k in ['mc','hmc','sum']],loc='upper left',columns=1)
    for ax,k,letter in zip(rest,['mc','hmc','sum'],'CDE'):
        panel(ax,letter,LABEL[k]+' response')
        q=pred[pred.target==k]
        for key,style in zip(['ub','ac','z','atac'],['o','s','D','^']):
            data=q[q.mark.eq(key)].pivot(index='arm_kb',columns=['chip','dna'],values='last')*100
            x=data.index.to_numpy()
            ax.fill_between(x,data.min(1),data.max(1),color=TINT[key],alpha=.10,lw=0)
            ax.plot(x,data.mean(1),color=TINT[key],lw=1.6,ms=4.5,marker=style)
        ax.set_xscale('log')
        ticks=[1,4,8,25,100,400]
        ax.set_xticks(ticks,[str(z) for z in ticks])
        ax.set_xlabel('Width of each adjacent window (kb)')
        ax.set_xlim(.85,500)
        ax.set_ylim(-.22,6.6)
    rest[0].set_ylabel('Increment in held-out Q² × 100')
    line_legend(rest[-1],[(TITLE[k],TINT[k]) for k in ['ub','ac','z','atac']],loc='upper left',columns=2,fontsize=8.6)
    fig.text(.125,.005,'A–B   Distal regulatory sites in the normal atlas. Each arm has ≥3 measured CpGs. B weights the strongest fifth by asymmetry to balance controls.',fontsize=9,color=SOFT)
    fig.text(.125,-.020,'C–E   Disjoint adjacent windows on a fixed genome grid. Ten chromatin measurements enter the model. Curves show each term added last.',fontsize=9,color=SOFT)
    fig.text(.125,-.045,'Lines in B and bands in C–E span four combinations of chromatin split and DNA batch. These are sensitivity ranges. Each DNA batch has 2 pools per genotype.',fontsize=9,color=SOFT)
    save(fig,FIG/'scale')
if __name__=='__main__':draw()
