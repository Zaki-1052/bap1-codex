# reviews/synthesis_contacts/code/figure.py
"""Show the age-specific library values, conditional comparisons and loop cross-check."""
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator, FuncFormatter
from anchors import OUT

mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'svg.fonttype':'none',
                     'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
                     'axes.edgecolor':'#bccbd2','xtick.color':'#3d5464','ytick.color':'#193447','text.color':'#193447',
                     'figure.facecolor':'white','axes.facecolor':'white','axes.labelcolor':'#193447'})
INK='#193447'; MUT='#c34b20'; CTRL='#00756c'; PURPLE='#66489a'; GRAY='#718795'; LIGHT='#dce4e9'
x=pd.read_table(OUT/'results/by_library.tsv').query('scheme=="balanced" and panel=="hub"')
z=pd.read_table(OUT/'results/contrasts.tsv').query('scheme=="balanced" and comparison=="adult"')
l=pd.read_table(OUT/'results/short_loops.tsv').query('scheme=="balanced" and comparison=="adult" and panel=="both_PC"')
fig=plt.figure(figsize=(11.2,8.2))
def words(x,y,s,size=10,weight='normal',color=INK,align='left'):
    return fig.text(x,y,s,fontsize=size,weight=weight,color=color,ha=align,va='center')
def legend(x,y,labels,colors,shapes):
    handles=[Line2D([],[],marker=m,markersize=6.3,color=c,lw=0) for c,m in zip(colors,shapes)]
    fig.legend(handles,labels,bbox_to_anchor=(x,y),loc='center',ncol=2,frameon=False,
               columnspacing=1.4,handletextpad=.35,handlelength=1.1,fontsize=9.6,borderaxespad=0)
def prep(ax):
    ax.tick_params(axis='y',length=0,pad=7,labelsize=9.5)
    ax.tick_params(axis='x',length=3,labelsize=9)
    ax.grid(axis='x',color=LIGHT,linewidth=.6,zorder=0)
    ax.set_axisbelow(True)
def percent(v):
    return f'{v:+.1f}%'.replace('-', '−')
def interval(ax,r,y,clr,sym):
    ax.plot([r.pct_lo,r.pct_hi],[y,y],color=clr,linewidth=1.6,zorder=2)
    ax.scatter([r.pct],[y],color=clr,s=37,marker=sym,edgecolor='white',lw=.5,zorder=3)
    ax.text(1.02,y,percent(r.pct),color=clr,size=9,va='center',transform=ax.get_yaxis_transform())

words(.03,.952,'At the strongest H3K27me3 sites, distant contacts weaken most',17,'bold')
words(.03,.915,'Mouse cerebellum  ·  25 kb Hi-C  ·  Three libraries per genotype at each age  ·  Sites ranked by control chromatin',10.4,color='#425e71')
words(.03,.858,'A   Contact preference among 430 sites in the top 0.5% of adult control H3K27me3',11.2,'bold')
legend(.83,.858,['Control','Bap1 mutant'],[CTRL,MUT],['o','s'])
labels={'short':'0.1 to <1 Mb','middle':'1 to <3 Mb','long':'≥3 Mb','trans':'Trans'}
for left,age in [(.171,'P13'),(.628,'adult')]:
    ax=fig.add_axes([left,.553,.315,.238])
    prep(ax)
    ax.axvline(1,color=GRAY,lw=.9,ls='--')
    ax.set_xscale('log',base=2)
    ax.set_xlim(.88,6.5)
    ax.set_ylim(-.53,3.53)
    ax.set_xticks([1,1.5,2,3,4,6],['1','1.5','2','3','4','6'])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_yticks(np.arange(3,-1,-1),list(labels.values()))
    ax.set_title('P13' if age=='P13' else 'Adult',weight='bold',loc='left',fontsize=10.5,pad=6)
    for j,band in enumerate(labels):
        pair=[]
        for cond,dy,col,shape in [('ctrl',.125,CTRL,'o'),('mut',-.125,MUT,'s')]:
            f=x[(x.age==age)&(x.genotype==cond)&(x.band==band)].sort_values('sample')
            assert len(f)==3
            y=3-j+dy
            vals=np.exp2(f.preference.to_numpy())
            ax.scatter(vals,y+np.array([-.075,0,.075]),color=col,s=21,marker=shape,
                       edgecolors='white',linewidth=.55,zorder=3)
            pair.append(np.exp2(f.preference.mean()))
        ax.plot(pair,[3-j+.125,3-j-.125],lw=1,color='#9daeb8',zorder=1)
    ax.set_xlabel('Observed / expected after adjusting for contact totals',fontsize=9.2,labelpad=6)
fig.add_artist(Line2D([.03,.965],[.476,.476],transform=fig.transFigure,color=LIGHT,linewidth=1))
words(.03,.438,'B   Short cis contacts in adults',11.2,'bold')
words(.55,.438,'C   Distant contacts in adults',11.2,'bold')
legend(.27,.393,['Distance within chromosome','Also adjust for totals'],[GRAY,PURPLE],['D','o'])
legend(.795,.393,['≥3 Mb','Trans'],[CTRL,PURPLE],['s','o'])
bx=fig.add_axes([.217,.167,.222,.197])
cx=fig.add_axes([.707,.167,.210,.197])
for ax,limits,ticks in [(bx,(-10,25),[-10,0,10,20]),(cx,(-45,15),[-40,-30,-20,-10,0,10])]:
    prep(ax)
    ax.set_ylim(-.49,3.5)
    ax.set_xlim(*limits); ax.set_xticks(ticks)
    ax.axvline(0,color=GRAY,lw=.9,ls='--')
    ax.set_xlabel('Mutant vs control (%)',fontsize=9.6,labelpad=5)
    for y in [.5,1.5,2.5]: ax.axhline(y,linewidth=.5,color='#edf1f3')
bx.set_yticks([3,2,1,0],['Top 0.5%\n278 bin pairs','Ranks 2.5–12%¹\n49,871 pairs','P13 loop candidates\n437 pairs','Adult loop candidates\n305 pairs'])
cx.set_yticks([3,2,1,0],['Top 0.5%\n430 bins','Same bins at all ranges\n224 bins','Excluding Hox ±1 Mb\n403 bins','Ranks 2.5–12%¹\n8,179 bins'])
for j,key in enumerate(['hub','ordinary','P13','adult']):
    for m,off,col,shape in [('enrichment',.14,GRAY,'D'),('preference',-.14,PURPLE,'o')]:
        q=z[(z.panel==key)&(z.metric==m)&(z.band=='short')] if j<2 else l[(l.selection==key)&(l.metric==m)]
        assert len(q)==1
        interval(bx,q.iloc[0],3-j+off,col,shape)
for j,p in enumerate(['hub','hub_joint','hub_nohox','ordinary']):
    for b,off,col,shape in [('long',.14,CTRL,'s'),('trans',-.14,PURPLE,'o')]:
        q=z[(z.panel==p)&(z.metric=='preference')&(z.band==b)]
        assert len(q)==1
        interval(cx,q.iloc[0],3-j+off,col,shape)
words(.03,.083,'A shows all libraries on a log scale. B and C show geometric mean changes and nominal 95% Welch intervals across libraries.',9.6)
words(.03,.058,'The adjusted expectation preserves each bin’s contacts at that range or with that chromosome. C uses this expectation throughout.',9.6)
words(.03,.032,'¹ Ranks start at the strongest signal. Loop candidates have two distal H3K27me3 anchors without H3K27ac. No differential cutoff was applied.',8.9,color='#425e71')
fig.canvas.draw()
renderer=fig.canvas.get_renderer()
for txt in fig.findobj(mpl.text.Text):
    if not txt.get_visible() or not txt.get_text(): continue
    box=txt.get_window_extent(renderer).transformed(fig.transFigure.inverted())
    assert box.x0>=0 and box.x1<=1 and box.y0>=0 and box.y1<=1,(txt.get_text(),box)
for ext in ['svg','pdf','png']:
    fig.savefig(OUT/'figures'/('preference.'+ext),dpi=185)
print('Contact figure exported. No text extends off the canvas.')
