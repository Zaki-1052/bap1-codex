# research/reviews/synthesis_activity/code/figures.py
"""Display how control rank and independently measured developmental history differ."""
from common import D,O,write
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator

INK='#172e42'
SOFT='#495e73'
GRID='#d9e2e8'
WT='#18608a'
KO='#b7462f'
AGES={'P12':'#277493','adult':'#8b477f'}
REF={'Zhao':'#006d67','Frank':'#795399'}
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10.5,'text.color':INK,
    'axes.labelcolor':INK,'axes.edgecolor':SOFT,'axes.spines.right':False,'axes.spines.top':False,
    'axes.labelsize':10.5,'axes.titlesize':12,'axes.titleweight':'bold','axes.titlepad':10,
    'axes.linewidth':.7,'xtick.color':INK,'ytick.color':INK,'xtick.labelsize':10,
    'ytick.labelsize':10,'xtick.major.width':.65,'ytick.major.width':.65,
    'lines.linewidth':1.8,'legend.frameon':False,'legend.fontsize':9.5,
    'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white'})


def read(name):
    return pd.read_csv(O/(name+'.tsv'),sep='\t')


def put(fig,stem):
    for ext in ('png','pdf'):
        fig.savefig(D/'figures'/(stem+'.'+ext),facecolor='white',dpi=165)
    plt.close(fig)


def stylize(ax,ytitle):
    ax.set_axisbelow(True)
    ax.grid(axis='y',lw=.55,c=GRID)
    ax.set_ylabel(ytitle)


def history():
    fig=plt.figure(figsize=(11.3,8.2))
    gs=fig.add_gridspec(2,2,left=.095,right=.965,top=.847,bottom=.205,wspace=.34,hspace=.6)
    a,b,c,d=[fig.add_subplot(gs[i,j]) for i in range(2) for j in range(2)]
    fig.text(.036,.953,'Adult H3K27ac share falls less at sites active later in the granule-cell reference',
             fontsize=15,weight='bold')
    fig.text(.036,.913,'Mouse cerebellum   •   7,300 later and 7,219 earlier sites   •   The same external groups enter both assays',
             color=SOFT,fontsize=10.5)
    src=read('specificity_balance').query('target=="Zhao" and subset=="all"').set_index('feature').loc[['d4','d8','d14']]
    x=np.array([10,14,20])
    a.set_title('A   Normal labeled granule cells',loc='left')
    for key,col,name,marker in [('high',REF['Zhao'],'Later','o'),('low','#b57231','Earlier','s')]:
        y=src[key]/((src.high+src.low)/2)
        a.plot(x,y,lw=2.3,marker=marker,ms=6,mec='white',mew=.65,color=col)
        a.text(20.45,y.iloc[-1],name,color=col,va='center',weight='bold')
    a.set_xticks(x,['P10','P14','P20'])
    a.set_xlim(9.1,23.);a.set_ylim(.65,1.35)
    a.yaxis.set_major_locator(MultipleLocator(.2))
    stylize(a,'H3K27ac relative to both groups')
    a.set_xlabel('Normal reference age (Zhao et al.)')
    b.set_title('B   Every adult mutant exceeds the limit',loc='left')
    raw=read('history_libraries').query('target=="Zhao" and model=="all_measured" and subset=="original" and age=="adult"')
    ctrl=raw[raw.genotype=='ctrl']
    top=ctrl.hi_bound.max()
    bottom=ctrl.lo_bound.min()
    b.axhspan(bottom,top,color='#e5eff5')
    b.text(1.57,.085,'Full range after\nflattening any\ncontrol profile',ha='right',va='center',color=WT,fontsize=9)
    for k,(gt,col) in enumerate([('ctrl',WT),('mut',KO)]):
        g=raw[raw.genotype==gt].sort_values(['date','sample'])
        mean=g.observed.mean()
        b.plot([k-.28,k+.28],[mean]*2,lw=2.1,color=col,zorder=2)
        for xx,r in zip(np.linspace(k-.2,k+.2,len(g)),g.itertuples()):
            shape=['o','^','s'][sorted(raw.date.unique()).index(r.date)]
            b.scatter(xx,r.observed,s=50,color=col,edgecolor='white',lw=.8,marker=shape,zorder=3)
        b.text(k+.29,mean,f'  {mean:+.3f}',ha='left',va='center',fontsize=9.5,weight='bold',color=col)
    b.axhline(top,color=WT,lw=.85,ls=(0,(4,3)))
    b.text(-.40,top+.019,f'Largest limit  {top:.3f}',color=WT,va='bottom',fontsize=9)
    b.set_xticks([0,1],['Control','Bap1 mutant'])
    b.set_xlim(-.45,1.65);b.set_ylim(-.035,.60)
    b.yaxis.set_major_locator(MultipleLocator(.2))
    b.set_ylabel('H3K27ac, log₂(later / earlier)')
    b.set_xlabel('Adult H3K27ac CUT&RUN')
    c.set_title('C   Both classes lose acetylation share',loc='left')
    y=read('amounts').query('target=="Zhao" and age=="adult" and zone=="center"')
    for j,(key,col,name,marker) in enumerate([('high',REF['Zhao'],'Later','o'),('low','#b57231','Earlier','s')]):
        test=y[y.group==key].set_index('mark').loc[['ac','ub']]
        xx=np.arange(2)+(-.085 if j==0 else .085)
        c.errorbar(xx,test.delta,yerr=[test.delta-test.lo,test.hi-test.delta],fmt=marker,ms=7,
                   color=col,lw=1.8,capsize=3,label=name,mec='white',mew=.75)
        for pos,r in zip(xx,test.itertuples()):
            c.text(pos+(-.055 if j==0 else .055),r.delta,f'{r.delta:+.2f}'.replace('-','−'),
                   va='center',ha='right' if j==0 else 'left',color=col,fontsize=9)
    c.set_xticks([0,1],['H3K27ac','H2AK119ub'])
    c.set_xlim(-.44,1.44);c.set_ylim(-.82,.64);c.yaxis.set_major_locator(MultipleLocator(.3))
    c.axhline(0,color=SOFT,lw=.9)
    stylize(c,'Mutant − control, log₂ read share')
    c.legend(loc='upper left',ncol=2,handlelength=.8,columnspacing=1.2)
    c.set_xlabel('Adult CUT&RUN at the same 1,001 bp')
    d.set_title('D   The weakest sites differ in direction',loc='left')
    z=read('quintiles').query('target=="Zhao" and age=="adult"')
    means=z.groupby('rank').effect.mean()
    d.plot(means.index,means,lw=2,color=REF['Zhao'],zorder=2)
    for j,(_,s) in enumerate(z.groupby('date')):
        d.scatter(s['rank']+(j-1)*.085,s.effect,marker=['o','^','s'][j],s=36,
                  facecolor='white',edgecolor=REF['Zhao'],lw=1.1,zorder=3)
    d.axhline(0,color=SOFT,lw=.85)
    d.set_xticks(np.arange(1,6),['1\nWeak','2','3','4','5\nStrong'])
    d.set_xlim(.65,5.35);d.set_ylim(-.21,.5)
    d.yaxis.set_major_locator(MultipleLocator(.2))
    stylize(d,'Mutant − control, log₂(later / earlier)')
    d.set_xlabel('Control H3K27ac fifth from other collections',labelpad=0)
    lines=[
        'A   Each signal is divided by the two-group mean for its age. The groups were balanced on P14, whole-cerebellum P7 and P60 signals, and other features.',
        'B   Points are libraries, lines are group means. Shading spans all order-preserving, nonexpanding transformations of measured controls.',
        'C   Points are changes in library share with 95% intervals adjusted for collection. H3K27ac, 5 per genotype. H2AK119ub, 6 per genotype.',
        'D   Symbols distinguish the three adult collections as in B. The line gives their equal-weight mean. All panels describe genomic groups.']
    for j,line in enumerate(lines):
        fig.text(.036,.107-.025*j,line,color=SOFT,fontsize=9)
    put(fig,'history')


def curves():
    fig=plt.figure(figsize=(11.4,7.55))
    gs=fig.add_gridspec(2,2,left=.093,right=.968,top=.839,bottom=.184,wspace=.33,hspace=.58)
    fig.text(.036,.947,'Control acetylation predicts the relative H2AK119ub response across both ages',
             fontsize=14.5,weight='bold')
    fig.text(.036,.90,'Each point compares a group of sites chosen using other H3K27ac control collections. The sites are the same across marks.',
             color=SOFT,fontsize=10.5)
    table=read('deciles').query('subset=="original"')
    parts=[]
    for i,(panel,spec) in enumerate([('frank','84,977 distal DNase sites'),('lineage','36,419 P14-active atlas sites')]):
        for j,(mark,zone,lab) in enumerate([('ac','center','H3K27ac within 500 bp'),('ub','shoulders','H2AK119ub at 1 to 3 kb')]):
            ax=fig.add_subplot(gs[i,j])
            letter='ABCD'[i*2+j]
            ax.set_title(f'{letter}   {lab}',loc='left')
            fs=table[(table.panel==panel)&(table.mark==mark)&(table.zone==zone)]
            for age,color in AGES.items():
                a=fs[fs.age==age]
                for date,sub in a.groupby('ac_hold'):
                    ax.plot(sub.bin,sub.shift_centered,lw=.8,color=color,alpha=.47,ls=(0,(2,2)))
                g=a.groupby('bin').shift_centered.mean()
                assert abs(g.sum())<1.e-7
                parts.append(g.rename('mean_shift').reset_index().assign(panel=panel,age=age,mark=mark,zone=zone))
                ax.plot(g.index,g,marker='o' if age=='P12' else 's',ms=4.5,lw=1.75,
                        color=color,label=age.capitalize() if age=='adult' else age,mec='white',mew=.45)
            ax.set_xticks(np.arange(1,11))
            ax.set_xlim(.6,10.4)
            ax.set_ylim((-.84,.62) if i==0 else (-.50,.65))
            assert ax.get_ylim()[0]<fs.shift_centered.min() and ax.get_ylim()[1]>fs.shift_centered.max()
            ax.yaxis.set_major_locator(MultipleLocator(.2))
            ax.axhline(0,color=SOFT,lw=.8,ls=(0,(2,3)))
            stylize(ax,'Relative log₂ change')
            ax.set_xlabel('Control H3K27ac decile')
            ax.text(.025,.956 if j==0 else .045,spec,color=SOFT,transform=ax.transAxes,ha='left',
                    va='top' if j==0 else 'bottom',fontsize=9)
            if i==0 and j==1:ax.legend(loc='upper left',ncol=2,handlelength=1.6)
    write(pd.concat(parts,ignore_index=True),'figure_deciles.tsv')
    fig.text(.036,.09,'Dashed lines show each held-out collection split. Solid lines give the mean across splits, centered by subtracting the ten-decile mean.',fontsize=9.3,color=SOFT)
    fig.text(.036,.061,'P12 has 4 libraries per genotype for each mark. Adults have 5 for H3K27ac and 6 for H2AK119ub. H2AK119ub splits reuse libraries.',fontsize=9.3,color=SOFT)
    fig.text(.036,.032,'Changes are mutant minus control. Overall mark abundance cannot be inferred. The two rows use different sites and y-axis ranges.',fontsize=9.3,color=SOFT)
    put(fig,'curves')


if __name__=='__main__':
    print('Matplotlib',mpl.__version__)
    history()
    curves()
