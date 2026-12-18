# investigations/acquisition/plot_marks.py
"""Show absolute frequencies, average DNA differences, and estimates in each WGBS pilot pair."""
from tiles import *
from graphics import *
from matplotlib.patches import Patch
from matplotlib.ticker import PercentFormatter

LABELS={'both':'Both higher','k4_alone':'H3K4me3 only','ring_alone':'RING1B only','neither':'Neither',
        'ac':'H3K27ac higher','ac_loss':'H3K27ac lower'}
PANELS=[('gain20',['both','k4_alone','ring_alone','neither']),('loss20',['ac','ac_loss'])]
DN='#146b89'
UP='#bd592e'
MID='#d6e0e8'
DARK='#193245'
T1='#348878'
T2='#82518f'


def data():
    q=read(TAB/'reach_splits.tsv.gz').query("model=='main' and early==1 and late==1").set_index(['group','signal'])
    all4=read(TAB/'reach.tsv.gz').query("model=='main' and measure=='total_adult'").set_index(['group','signal'])
    pilots=read(TAB/'outside.tsv.gz').query("measure=='pilot' and definition=='lab_tiles' and against.isna()").set_index(['group','signal','mode'])
    rows=[]
    for name,groups in PANELS:
        for k in groups:
            r=q.loc[(name,k),:]
            s=all4.loc[(name,k),:]
            lo=int(r.n_adult_down5);hi=int(r.n_adult_up5)
            info=dict(panel=name,selection=k,label=LABELS[k],n=int(r.n),lower=lo,near=int(r.n)-lo-hi,higher=hi,
                    evoC=s.value,lo=s.lo,hi=s.hi,evo_min=s.n_min,evo_max=s.n_max)
            for lab in ['b1','b2']:
                p=pilots.loc[(name[:-2],k,lab),:]
                info[lab]=p.value
                for fld in ['lo','hi','n_min','n_max']:info[lab+'_'+fld]=p[fld]
            rows.append(info)
    t=pd.DataFrame(rows)
    assert (t.lower+t.near+t.higher==t.n).all()
    write(t,TAB/'mark_figure.tsv',float_format='%.10g')
    return t


def bars(ax,frame):
    ticks=[]
    for i,r in enumerate(frame.itertuples()):
        ticks.append(f'{r.label}  ({r.n:,})')
        left=0
        for k,color in [('lower',DN),('near',MID),('higher',UP)]:
            w=100.*getattr(r,k)/r.n
            ax.barh(i,w,height=.62,left=left,color=color,edgecolor='white',lw=.65)
            if w>6.5:
                ax.text(left+.5*w,i,f'{w:.0f}%',ha='center',va='center',color=INK if k=='near' else 'white',
                        fontsize=8.2 if w<11 else 9.3,fontweight='bold')
            left+=w
        assert abs(left-100)<.0001
    ax.set(yticks=range(len(frame)),yticklabels=ticks,xlim=(0,100),ylim=(len(frame)-.5,-.5),xticks=[0,25,50,75,100])
    ax.xaxis.set_major_formatter(PercentFormatter(decimals=0))
    ax.tick_params(axis='y',length=0)
    ax.spines['left'].set_visible(False)
    ax.spines['bottom'].set_color(GRID)


def forest(ax,frame):
    for i,r in enumerate(frame.itertuples()):
        for key,c,dy,fmt in [('evoC',DARK,-.20,'o'),('b1',T1,0.,'s'),('b2',T2,.20,'D')]:
            name='' if key=='evoC' else key+'_'
            x=getattr(r,key);lo=getattr(r,name+'lo');hi=getattr(r,name+'hi')
            ax.plot([lo,hi],[i+dy]*2,lw=1.2,c=c,solid_capstyle='round')
            ax.scatter(x,i+dy,s=20 if key=='evoC' else 14,marker=fmt,c=c,lw=.4,edgecolor='white',zorder=3)
            if key=='evoC':
                left=x<0
                ax.text(lo-1 if left else hi+1,i+dy,f'{x:+.1f}',ha='right' if left else 'left',va='center',c=c,fontweight='bold',fontsize=8.8)
            assert lo>=-16 and hi<=28,(r,key,lo,hi)
        if i>0:ax.axhline(i-.5,color=GRID,lw=.6)
    ax.axvline(0,color=SOFT,ls=(0,(3,3)),lw=.8,zorder=1)
    ax.set(xlim=(-17,28),ylim=(len(frame)-.5,-.5),xticks=[-10,0,10,20],yticks=[])
    ax.spines['left'].set_visible(False)
    ax.spines['bottom'].set_color(GRID)


def main():
    d=data()
    fig=plt.figure(figsize=(11.35,7.25))
    grid=fig.add_gridspec(2,2,left=.205,right=.985,top=.755,bottom=.215,width_ratios=[1.15,1],height_ratios=[2,1],
                          wspace=.21,hspace=.58)
    fig.text(.025,.96,'Chromatin changes distinguish large local DNA shifts in both directions',
             fontweight='bold',fontsize=14.5,color=INK)
    fig.text(.025,.911,'Adult Bap1 mutant minus control   •   500 bp windows   •   DNA groups defined in separate normal samples',
             fontsize=10.2,color=SOFT)
    fig.legend(handles=[Patch(color=DN,label='Lower by >5 points'),Patch(color=MID,label='Within 5 points'),
                        Patch(color=UP,label='Higher by >5 points')],loc='upper left',bbox_to_anchor=(.06,.881),ncols=3,
                        columnspacing=1.4,handlelength=1.1,fontsize=9.4)
    fig.legend(handles=[Line2D([],[],ls='',marker=m,c=c,label=key,ms=5.8)
             for key,c,m in [('evoC',DARK,'o'),('WGBS pair 1',T1,'s'),('WGBS pair 2',T2,'D')]],
             loc='upper left',bbox_to_anchor=(.627,.881),ncols=3,columnspacing=1.3,handletextpad=.35,fontsize=9.4)
    for i,(p,_) in enumerate(PANELS):
        a=fig.add_subplot(grid[i,0]);b=fig.add_subplot(grid[i,1]);frame=d[d.panel==p]
        bars(a,frame);forest(b,frame)
        if i==0:
            panel(a,'A','Where controls normally gain modified CG')
            panel(b,'B','Mean difference in modified CG')
        else:
            panel(a,'C','Where controls normally lose modified CG')
            panel(b,'D','Mean difference in modified CG')
            a.set_xlabel('Adult differences by window')
            b.set_xlabel('Percentage points')
    fig.text(.025,.119,'A and C show rounded frequencies for the first split. In C, 20/3,043 fall >5 points. H3K4me3 and RING1B in A and B refer\n'
             'to a >0.5 log₂ increase screen. Window counts are in parentheses. C and D omit intermediate and low-count regions.\n'
             'B and D average the available assignments. Lines show 95% genomic intervals with the samples held fixed. The four male pilot\n'
             'mice also contributed to the eight adult evoC pools. Coverage and eligible sites vary, particularly in the second pilot pair.',
             color=SOFT,va='top',fontsize=9,linespacing=1.42)
    save(fig,BASE/'figures/marks')


if __name__=='__main__':main()
