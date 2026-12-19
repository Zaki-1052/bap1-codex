# investigations/polycomb/code/plot_timing.py
"""Show all H3K27me3 libraries, same-side results and direct age comparisons."""
from plot_joint import *
import argparse
from matplotlib.colors import TwoSlopeNorm

BROWN='#a45820'
MIST='#edf4f7'
MINT='#c6e7e1'
PLUM='#82385a'
ZONE=['inner','near','outer']
LAB=['1–2','3–10','11–50']

def panel(fig,x,y,letter,title,sub):
    fig.text(x,y,letter,color=BLUE,weight='bold',ha='left',va='top',size=13)
    fig.text(x+.022,y,title,color=INK,weight='bold',ha='left',va='top',size=12.4)
    fig.text(x+.022,y-.030,sub,color=QUIET,ha='left',va='top',size=9.4)

def sample_panel(ax,v):
    simple(ax)
    ax.axhline(0,color=QUIET,lw=.75,zorder=1)
    for i,(age,color) in enumerate([('P12',BLUE),('adult',PLUM)]):
        x=v[v.stage==age].sort_values(['condition','rep'])
        assert len(x)==8
        start=2.45*i
        pairs=x.pivot(index='rep',columns='condition',values='contrast')
        assert pairs.index.to_list()==[1,2,3,4]
        jitter=np.linspace(-.145,.145,4)
        for j,(tag,row) in enumerate(pairs.iterrows()):
            at=np.array([start,start+1])+jitter[j]
            ax.plot(at,row[['ctrl','mut']],lw=1.15,color=color,alpha=.55,zorder=2)
            ax.scatter(at,row[['ctrl','mut']],s=36,edgecolor=color,facecolor=['white',color],linewidth=1.3,zorder=3)
        change=pairs.mut.mean()-pairs.ctrl.mean()
        ax.text(start+.5,.98,f'Δ {change:+.2f}',ha='center',va='top',weight='bold',size=10,color=color,
              transform=ax.get_xaxis_transform())
    ax.set_xlim(-.38,3.82)
    ax.set_xticks([0,1,2.45,3.45],['P12\ncontrol','P12\nmutant','Adult\ncontrol','Adult\nmutant'])
    low=v.contrast.min();high=v.contrast.max()
    ax.set_ylim(min(-1.34,low-.12),max(.94,high+.33))
    ax.set_ylabel('H3K27me3  log₂(upper / lower)',labelpad=7)

def heatmap(ax,q):
    matrix=q.pivot(index='region',columns='where',values='adult').reindex(index=ZONE,columns=ZONE).to_numpy()
    assert matrix.shape==(3,3) and np.isfinite(matrix).all()
    palette=LinearSegmentedColormap.from_list('regions',[BLUE,'#f7fafc','#e9b897'])
    bound=max(.6,abs(matrix.min())*1.05)
    ax.imshow(matrix,aspect='auto',cmap=palette,norm=TwoSlopeNorm(0,-bound,bound))
    for i in range(3):
        for j in range(3):
            color='white' if matrix[i,j]<-.65*bound else INK
            ax.text(j,i,f'{matrix[i,j]:+.2f}'.replace('-','−'),weight='bold' if i==j else 'normal',size=13,
                    va='center',ha='center',color=color)
            if i==j:ax.add_patch(mpl.patches.Rectangle((j-.487,i-.487),.974,.974,ec=INK,fc='none',lw=1.5))
    ax.set_yticks(range(3),LAB)
    ax.set_xticks(range(3),LAB)
    ax.set_xlabel('H3K27me3 interval (kb)',labelpad=7)
    ax.set_ylabel('H3K36me2 interval (kb)',labelpad=7)
    ax.tick_params(length=0,pad=7)
    ax.spines['left'].set_visible(False);ax.spines['bottom'].set_visible(False)

def draw_intervals(ax,records):
    ax.axhline(0,color=QUIET,lw=.75)
    simple(ax)
    for i,(age,label,col) in enumerate([('early','P12',BLUE),('adult','Adult',PLUM)]):
        x=np.arange(len(records))+(i-.5)*.27
        t=records[age].to_numpy()
        l=records[age+'_low'].to_numpy();h=records[age+'_high'].to_numpy()
        assert np.all(l<=t) and np.all(t<=h)
        ax.errorbar(x,t,yerr=np.stack([t-l,h-t]),fmt='o',mec='white',mew=.7,ms=8,color=col,
                  elinewidth=1.65,capsize=3,label=label)
    ax.set_xlim(-.58,3.58)
    ax.set_xticks(range(len(records)),['Different\nsites','1–2 kb','3–10 kb','11–50 kb'])
    ax.set_ylabel('Mutant − control\nin log₂ H3K27me3 ratio',labelpad=7)
    ax.set_ylim(min(-1.48,records.adult_low.min()-.09),.17)
    ax.legend(loc='lower right',frameon=False,ncol=2,borderpad=.5)
    ax.axvline(.5,color='#98acbb',lw=.75,ls='--')

def refits(ax,d):
    ax.set_axisbelow(True)
    ax.grid(axis='x',color=PALE,linewidth=.7)
    ax.axvline(0,color=QUIET,lw=.75)
    rows=[('complete','All complete sites'),('nonoverlap','Nonoverlapping'),('within_gene','Inside one gene')]
    for j,(scope,tag) in enumerate(rows):
        q=d[d.scope==scope].set_index('region').loc[ZONE]
        y=2-np.arange(3)+(.18-j*.18)
        v=q.interaction.to_numpy();lo=q.low.to_numpy();hi=q.high.to_numpy()
        color=[INK,BLUE,BROWN][j]
        ax.errorbar(v,y,xerr=np.stack([v-lo,hi-v]),fmt=['o','s','D'][j],ms=5.5,color=color,
                    elinewidth=1.45,capsize=2.5,label=tag)
    ax.set_xlim(min(-.6,d.low.min()-.03),max(.07,d.high.max()+.03))
    ax.set_ylim(-.5,2.42)
    ax.set_yticks([2,1,0],[f'{k} kb' for k in LAB])
    ax.set_xlabel('Adult − P12 difference in genotype effects (log₂)',labelpad=7)
    ax.tick_params(length=3,pad=5)
    ax.legend(loc='lower center',bbox_to_anchor=(.5,1.015),frameon=False,ncol=3,fontsize=8.5,
              columnspacing=1.35,handlelength=1.25,borderpad=.25)

def main(kind):
    mode='plot' if kind=='plot' else 'map30'
    label='Normalized CUT&RUN tracks' if kind=='plot' else 'Mapped CUT&RUN fragments (MAPQ ≥30)'
    v=read(TAB/f'timing_{kind}_libraries.tsv.gz')
    v=v.query("mode==@mode and population=='primary' and rule=='base' and summary=='ratio' and region=='local'")
    a=read(TAB/f'timing_{kind}_effects.tsv.gz')
    a=a.query("mode==@mode and population=='primary' and rule=='base' and summary=='ratio' and region=='local'")
    assert len(a)==1
    q=read(TAB/f'side_{kind}_inference.tsv.gz')
    q=q.query("mode==@mode and driver=='k36me2' and model=='local' and frac==.25 and measure=='ratio'")
    m=q[(q.scope=='complete')&q['where'].isin(ZONE)]
    r=q[(q.region==q['where'])&q.scope.isin(['complete','nonoverlap','within_gene'])]
    assert len(m)==len(r)==9
    s=r[r.scope.eq('complete')].set_index('region').loc[ZONE]
    fig=plt.figure(figsize=(13.5,10.4),facecolor='white')
    fig.text(.044,.973,'The side with the larger H3K36me2 shift gains less H3K27me3',weight='bold',size=18,va='top')
    fig.text(.044,.935,f'{label} in Math1-Cre cerebellum. Differences compare the mutant and control groups at each age.',size=10.7,va='top',color=QUIET)
    panel(fig,.047,.878,'A','The groups separate most in adults','At 4,752 active H2AK119ub gains, each dot is one library.')
    panel(fig,.55,.878,'B','The position of the response matters','Adult genotype effect on the log₂ ratio of the two sides.')
    sample_panel(fig.add_axes([.102,.589,.342,.206]),v)
    heatmap(fig.add_axes([.63,.61,.303,.189]),m)
    panel(fig,.047,.48,'C','A stronger relative effect in adults','Between sites at left and between summit sides at right.')
    panel(fig,.55,.48,'D','Comparing the age difference directly','Intervals use matched distances for both histone marks.')
    draw_intervals(fig.add_axes([.102,.195,.342,.189]),pd.concat([a,s],ignore_index=True))
    refits(fig.add_axes([.63,.195,.313,.182]),r)
    fig.text(.045,.107,'Upper and lower refer to the highest and lowest quarters of adult H3K36me2 change. Lines in A link nominally matched control and mutant libraries.',
             color=QUIET,size=9.5)
    fig.text(.045,.082,'For the side comparisons, each split selects the 1,110 most unequal of 4,437 sites. Ratios compare the higher-change side with the opposite side.',
             color=QUIET,size=9.5)
    fig.text(.045,.057,'The analysis balances H2AK119ub and H3K27ac. Bars show conditional 95% intervals across four library pairs per age. The ages use different animals.',
             color=QUIET,size=9.5)
    save(fig,'timing_'+kind)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('kind',choices=['plot','raw'])
    main(p.parse_args().kind)
