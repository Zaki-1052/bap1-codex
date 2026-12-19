# investigations/polycomb/code/plot_rings.py
"""Frequencies, early history and assay strength at sites with new H3K27me3 peak coverage."""
from plot_timing import panel,BROWN,MIST,MINT,PLUM
from plot_joint import *
from matplotlib.patches import Patch

def relative_levels(ax,d,cut):
    ax.set_xscale('log');ax.set_yscale('log')
    ax.set_axisbelow(True)
    ax.grid(axis='both',which='major',color=PALE,lw=.6)
    ax.set_xlim(min(.0008,d.ref_ctrl.min()*.8),1.1);ax.set_ylim(min(.0018,d.ref_mut.min()*.8),3.5)
    ax.plot([.0018,1.1],[.0018,1.1],color=QUIET,lw=1.,ls='--')
    ax.axhline(cut,color=INK,ls=':',lw=1)
    ax.text(.00105,cut*1.12,'10th percentile',va='bottom',ha='left',color=INK,size=9)
    layers=[(False,False,'Neither event','#9cb0bc',6,.43),(False,True,'RING1B gain',BROWN,17,.81),
            (True,False,'New H3K27me3 peak',BLUE,26,.83),(True,True,'Both events',PLUM,36,1.)]
    names=[]
    for a,b,label,col,s,alpha in layers:
        sub=d[(d.relative_new==a)&(d.ring_gain==b)]
        ax.scatter(sub.ref_ctrl,sub.ref_mut,color=col,s=s,alpha=alpha,lw=.4 if a else 0,edgecolor='white',
                   rasterized=not(a or b),zorder=3 if a else 2)
        names.append(Line2D([],[],color=col,marker='o',ls='none',markersize=6,label=f'{label} ({len(sub):,})'))
    for axis in [ax.xaxis,ax.yaxis]:
        axis.set_major_locator(mpl.ticker.FixedLocator([.001,.01,.1,1]))
        axis.set_major_formatter(mpl.ticker.FuncFormatter(lambda x,p:f'{x:g}'))
        axis.set_minor_locator(mpl.ticker.NullLocator())
    ax.set_xlabel('Adult control H3K27me3 / reference median')
    ax.set_ylabel('Adult mutant H3K27me3 / reference median',labelpad=6)
    ax.legend(handles=names,bbox_to_anchor=(.52,-.21),loc='upper center',ncol=2,frameon=False,fontsize=9,
              handletextpad=.35,columnspacing=1.35)

def early(ax):
    tab=read(TAB/'history_overview.tsv').set_index('group')
    ix=['new_P12_both','new_P12_new','new_P12_neither']
    q=tab.loc[ix]
    assert q.n.sum()==54 and q.raw_gain.sum()==43 and q.always_gain.sum()==35
    y=np.arange(3)[::-1]
    colors=[BLUE,'#76b5ba','#e2e9ec']
    nums=[q.always_gain,q.raw_gain-q.always_gain,q.n-q.raw_gain]
    labels=['Gain in all eight analyses','Other primary gain call','No primary gain call']
    current=np.zeros(3)
    for j,(values,color,name) in enumerate(zip(nums,colors,labels,strict=True)):
        vals=values.to_numpy()
        ax.barh(y,vals,left=current,height=.58,color=color,label=name)
        for yi,a,v in zip(y,current,vals,strict=True):
            if v:ax.text(a+v*.5,yi,str(int(v)),ha='center',va='center',color='white' if j==0 else INK,size=10,weight='bold')
        current+=vals
    for yi,n in zip(y,q.n,strict=True):ax.text(n+.45,yi,f'n = {n}',va='center',size=9.2,color=QUIET)
    ax.set_xlim(0,30);ax.set_yticks(y,['Both groups','Mutant only','Neither group'])
    ax.set_xticks(np.arange(0,26,5));ax.set_ylim(-.52,2.51)
    ax.set_xlabel('Adult sites with new H3K27me3 peak coverage',labelpad=7)
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y',length=0,pad=6)
    ax.legend(loc='upper left',bbox_to_anchor=(-.03,-.20),frameon=False,ncol=2,columnspacing=1,fontsize=8.6,handlelength=1.15)

def frequency(ax,d):
    q=read(TAB/'ring_rates.tsv')
    q=q[q.subset.eq('primary')].set_index('endpoint')
    show=['ring_gain','map30_both_strict','map30_plus']
    names=['DiffBind gain','Separated in primary\n+ earlier gain','Higher mean signal']
    for i,key in enumerate(show):
        v=q.loc[key]
        assert v.n_case==54 and v.n_other==4698
        for k,(count,n,col) in enumerate([(v.events_case,v.n_case,PLUM),(v.events_other,v.n_other,BLUE)]):
            pos=2-i+.13-k*.26
            x=100*count/n
            ax.barh(pos,x,height=.21,color=col)
            ax.text(x+.85,pos,f'{int(count):,}/{int(n):,}',va='center',ha='left',fontsize=9,color=INK)
    ax.set_yticks([2,1,0],names)
    ax.set_xlim(0,94)
    ax.xaxis.set_major_locator(mpl.ticker.FixedLocator([0,20,40,60,80]))
    ax.xaxis.set_major_formatter(PercentFormatter(100))
    ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0,pad=7)
    ax.set_xlabel('Fraction with the indicated RING1B response',labelpad=7)
    ax.legend(handles=[Patch(color=PLUM,label='New H3K27me3 peak'),Patch(color=BLUE,label='Other sites')],
              loc='lower center',bbox_to_anchor=(.5,1.01),ncol=2,frameon=False,fontsize=9.1,handlelength=1.1)

def strength(ax):
    a=read(TAB/'ring_robustness.tsv.gz')
    x=a.query("mode=='map30' and measure=='mean' and scope=='all'").set_index('adjustment')
    q=x.loc[['unweighted','simple','other_control']]
    ax.grid(axis='x',color=PALE,lw=.6)
    ax.axvline(0,color=QUIET,lw=.8)
    y=np.array([2,1,0])
    for j,(yi,r) in enumerate(zip(y,q.itertuples(),strict=True)):
        lower,upper=r.welch_low,r.welch_high
        ax.errorbar([r.estimate],[yi],xerr=np.array([[r.estimate-lower],[upper-r.estimate]]),fmt='o',mec='white',mew=1.,
                    ms=8,elinewidth=1.5,capsize=3,color=[PLUM,BLUE,BROWN][j])
        ax.text(1.96,yi,f'{r.estimate:+.2f}',weight='bold',color=INK,va='center',size=10)
    ax.set_yticks(y,['Unweighted','Local match','Expanded match'])
    ax.set_xlim(-.25,2.3);ax.set_ylim(-.45,2.45)
    ax.set_xticks([0,.5,1,1.5,2])
    ax.set_xlabel('Mutant − control in log₂ RING1B ratio\n(new H3K27me3 sites / other sites)',labelpad=7)

def run():
    d=read(TAB/'ring_site_support.tsv.gz')
    assert len(d)==4752 and d.relative_new.sum()==54 and d.ring_gain.sum()==94
    assert (d.relative_new&d.ring_gain).sum()==19 and d.ref_ctrl.gt(0).all() and d.ref_mut.gt(0).all()
    ref=read(TAB/'joint_references_all.tsv')
    cut=ref[(ref.group=='reference')&(ref['quantile']==.1)].threshold.item()
    fig=plt.figure(figsize=(13.8,10.7),facecolor='white')
    fig.text(.045,.975,'A small group of active sites gains both H3K27me3 and RING1B',weight='bold',size=18,va='top')
    fig.text(.045,.936,'All 4,752 sites gain H2AK119ub and start inside adult control H3K27ac but outside adult control H3K27me3 peaks.',size=10.8,va='top',color=QUIET)
    panel(fig,.048,.888,'A','Relative H3K27me3 at each site','Every dot represents one H2AK119ub summit and a ±2 kb window.')
    panel(fig,.55,.888,'B','H3K27me3 was often higher by P12','Rows indicate P12 peak coverage at the same 54 summits.')
    relative_levels(fig.add_axes([.11,.593,.333,.203]),d,cut)
    early(fig.add_axes([.655,.595,.302,.202]))
    panel(fig,.048,.46,'C','How many sites gain RING1B?','Nineteen of the 54 new sites have a significant RING1B gain.')
    panel(fig,.55,.46,'D','The RING1B contrast weakens after matching','Mean RING1B signal is sensitive to the comparison sites.')
    frequency(fig.add_axes([.169,.185,.299,.165]),d)
    strength(fig.add_axes([.66,.185,.292,.17]))
    fig.text(.046,.095,'A new peak covers the summit in adult mutants. A RING1B gain covers it at FDR < 0.05. The H3K27me3 reference is a historical set of late peaks.',
             color=QUIET,size=9.4)
    fig.text(.046,.071,'P12 gain calls use a date-adjusted model in four libraries per genotype. The primary scale counts high-quality fragment midpoints per million.',
             color=QUIET,size=9.4)
    fig.text(.046,.047,'Separation means all three primary RING1B mutants exceed all three controls. The earlier pair is separate. Panel D shows 95% Welch intervals.',
             color=QUIET,size=9.4)
    save(fig,'ring_history')
if __name__=='__main__':run()
