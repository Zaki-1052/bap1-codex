# investigations/masking/figure.py
"""Plot measured H2AK119ub gains and DNA effects in the same matched 500 bp windows."""
from common import *
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE=Path(__file__).resolve().parent
DATA=HERE/'results'
FIG=HERE/'figures'
COL={'KR':'#6b389e','Ac':'#007866'}
GREY='#526a81'
DARK='#182c41'
BLUE='#08648f'
GOLD='#b8512a'
ARMS=['KR','Ac']
plt.rcParams.update({'font.size':10,'axes.labelcolor':DARK,'text.color':DARK,'xtick.color':DARK,
   'ytick.color':DARK,'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':GREY,
   'axes.linewidth':.65,'axes.titlesize':11,'pdf.fonttype':42,'svg.fonttype':'none'})


def style(ax,label):
    ax.set_title(label,loc='left',pad=12,fontweight='bold')
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#d7e2ea',lw=.6)
    ax.tick_params(labelsize=9,pad=4,length=3)


def libraries(ax):
    v=read(DATA/'checked_libraries.tsv.gz').query("tag=='ub_6' and scenario=='read_only'")
    assert len(v)==24 and v.run.nunique()==12
    style(ax,'A   H2AK119ub in each library')
    for i,arm in enumerate(ARMS):
        for j,gt in enumerate(['control','mutant']):
            p=v.loc[(v.group==arm)&(v['gt']==gt)].sort_values('pair')
            assert np.array_equal(p.pair,range(1,7))
            loc=i+.20*(j-.5)
            color=BLUE if j==0 else GOLD
            ax.scatter(loc+np.linspace(-.072,.072,6),p.cpm,s=24,color=color,marker='o' if j==0 else 's',
                edgecolor='white',lw=.5,zorder=4,label=gt.capitalize() if i==0 else None)
            ax.hlines(p.cpm.mean(),loc-.086,loc+.086,color=color,lw=1.9)
    ax.set(xticks=[0,1],xticklabels=['K4 + RING1B ↑','K27ac ↓'],ylabel='Weighted mean fragments per million',
           xlim=(-.43,1.43),ylim=(1.33,3.72))
    ax.legend(loc='upper center',frameon=False,fontsize=8.6,ncol=2,handletextpad=.3,columnspacing=1.2)


def curves(ax,title,key,limits,xlab):
    style(ax,title)
    z=read(DATA/'checked_curves.tsv.gz')
    z=z[z.variable==key]
    assert z.groupby(['cut','arm']).size().eq(8).all()
    a=z.groupby(['cut','arm']).cdf.mean().unstack()
    for arm in ARMS:
        assert (np.diff(a[arm])>=-1e-8).all()
        ax.plot(a.index,100*a[arm],color=COL[arm],lw=2.3,ls='--' if arm=='Ac' else '-')
    ax.set(ylabel='Matched weight at or below (%)',xlabel=xlab,ylim=(-3,103),xlim=limits)
    if key=='lab_logFC':ax.axvline(.5,color=GREY,lw=.7,ls=':')
    else:ax.axvline(0,color=GREY,lw=.8,ls=':')


def chemistry(ax):
    style(ax,'D   Mutant minus control in the four adult pool comparisons')
    x=read(DATA/'checked_support.tsv.gz').query("scenario=='read_only' and tag=='ub_6' and adjustment=='original'")
    y=x.groupby(['arm','pair'])[['total_adult','mc_adult','hmc_adult']].mean().reset_index()
    assert len(y)==8 and (x.groupby(['arm','pair']).size()==2).all()
    write(y,DATA/'plotted_dna.tsv')
    ax.axhline(0,color=GREY,lw=.65,ls='--')
    for i,k in enumerate(['total_adult','mc_adult','hmc_adult']):
        for j,arm in enumerate(ARMS):
            p=y[y.arm==arm].sort_values('pair')
            pos=i+(j-.5)*.3
            for s,r in enumerate(p.itertuples()):
                ax.scatter(pos+(s-1.5)*.045,getattr(r,k),marker='s' if r.pair[0]=='F' else 'o',
                           color=COL[arm],s=30,edgecolor='white',lw=.55,zorder=4)
            v=p[k].mean()
            ax.hlines(v,pos-.11,pos+.11,color=COL[arm],lw=1.75)
            ax.text(pos,p[k].max()+.82 if v>0 else p[k].min()-.9,f'{v:+.2f}'.replace('-','−'),
                  color=COL[arm],va='bottom' if v>0 else 'top',ha='center',weight='bold',fontsize=9.5)
    ax.set(xticks=range(3),xticklabels=['Total modified CG','5mCG','5hmCG'],ylim=(-10.8,12.3),
          xlim=(-.51,2.51),ylabel='DNA difference (percentage points)')


def forest(ax):
    style(ax,'E   Difference in total DNA response')
    rows=[]
    for tag,method,name in [('ub_6','read_only','All six pairs'),('ub_3','read_only','Three pairs, both maps'),
           ('ub_6','select_young','Select on P50 and P55'),('ub_6','select_older','Select on P60 and P68'),
           ('ub_6','high','Also require a gain peak')]:
        q=read(DATA/f'rematch_{tag}_estimates.tsv.gz')
        r=q[(q.scenario==method)&(q.arm=='difference')&(q.term=='total_adult')]
        assert len(r)==1
        rows.append(dict(label=name,tag=tag,method=method,effect=r.value.item(),lo=r.lo.item(),hi=r.hi.item()))
    tab=pd.DataFrame(rows)
    write(tab,DATA/'plotted_sensitivity.tsv')
    for i,z in enumerate(tab.itertuples()):
        y=len(rows)-i
        ax.hlines(y,z.lo,z.hi,color=BLUE,lw=1.6)
        ax.scatter(z.effect,y,s=35,color=BLUE,ec='white',lw=.7,zorder=4)
        ax.text(.36,y,f'{z.effect:.2f}'.replace('-','−'),va='center',weight='bold',size=9)
    ax.set(yticks=range(5,0,-1),yticklabels=tab.label,xlim=(-18,4.2),ylim=(.4,5.6),
           xticks=[-16,-12,-8,-4,0],xlabel='K4 + RING1B group minus K27ac group (points)')
    ax.axvline(0,ls=':',color=GREY,lw=.8)


def main():
    FIG.mkdir(exist_ok=True)
    print('matplotlib',matplotlib.__version__)
    fig=plt.figure(figsize=(13.7,9.05))
    fig.text(.038,.953,'Similar H2AK119ub gains accompany opposite changes in DNA modification',
             fontsize=17,weight='bold')
    fig.text(.038,.913,'Adult Bap1 mutant minus control   •   Control gain ≥20 points from P12 to adult   •   500 bp DNA windows, central 1 kb CUT&RUN',color=GREY,size=10.7)
    fig.text(.038,.868,'Adult chromatin response',weight='bold',size=10.5)
    n=read(DATA/'checked_support.tsv.gz').query("tag=='ub_6' and scenario=='read_only' and adjustment=='original'")
    assert n.groupby('arm').n.min().to_dict()=={'KR':568,'Ac':1540}
    assert n.groupby('arm').n.max().to_dict()=={'KR':592,'Ac':1665}
    legend=[Line2D([0],[0],lw=2.3,color=COL[a],ls='-' if a=='KR' else '--',
                   label='Higher H3K4me3 and RING1B  (568–592 windows)' if a=='KR' else 'Lower H3K27ac  (1,540–1,665)') for a in ARMS]
    fig.legend(handles=legend,bbox_to_anchor=(.23,.895),loc='upper left',frameon=False,ncol=2,fontsize=10.2)
    libraries(fig.add_axes([.077,.553,.225,.238]))
    curves(fig.add_axes([.396,.553,.245,.238]),'B   H2AK119ub distributions','lab_logFC',(.38,1.86),'Change in log₂ (fragments per million + 0.25)')
    curves(fig.add_axes([.728,.553,.245,.238]),'C   DNA distributions','total_adult',(-40,40),'Total modified CG change (points)')
    chemistry(fig.add_axes([.077,.199,.378,.235]))
    forest(fig.add_axes([.655,.199,.318,.235]))
    notes=['A–D use all six CUT&RUN libraries per genotype. Selection requires a log₂ increase >0.5 and ≥18 combined fragments. Matching uses local counts and control DNA.',
           'A shows measurements in the selected windows. B and C average eight overlapping assignments. D shows female squares and male circles, with horizontal means.',
           'E uses chromosome intervals (95%) conditional on the same DNA pools. “Both maps” requires the signal criteria on both reference genomes for the same three pairs.',
           'The two groups exclude their intersection. Absolute amounts of H2AK119ub per neuron and the order of the changes remain unknown.']
    for i,s in enumerate(notes):fig.text(.038,.112-i*.024,s,size=9,color=GREY)
    for ext in ['png','pdf','svg']:
        fig.savefig(FIG/('matched_reads.'+ext),dpi=168)
    print('Figure and directly plotted values saved')


if __name__=='__main__':main()
