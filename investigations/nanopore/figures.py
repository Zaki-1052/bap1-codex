# investigations/nanopore/figures.py
"""Figures use saved numerical summaries, with all mean, interval and per-mouse values exported."""
import argparse
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
from data import pd,np,TAB,FIG,write,read

INK='#183249'
GREY='#516476'
GRID='#d7e0e7'
BASE='#81909c'
M='#a74529'
H='#007970'
VIOLET='#6754a6'
CORE='#164970'
PAPER='#ffffff'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.edgecolor':GRID,
                     'axes.labelcolor':INK,'text.color':INK,'xtick.color':GREY,'ytick.color':GREY,
                     'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
                     'axes.axisbelow':True,'pdf.fonttype':42,'svg.fonttype':'none','figure.facecolor':PAPER})


def body(ax,xlim,xticks,ylim,zero=False):
    ax.set_xlim(*xlim)
    ax.set_xticks(xticks)
    ax.set_ylim(*ylim)
    ax.set_yticks([])
    ax.grid(axis='x',color=GRID,lw=.7)
    ax.tick_params(axis='x',length=0,pad=6)
    if zero:ax.axvline(0,color='#94a5b4',lw=1.2,zorder=1)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:g}'.replace('-','−')))


def signed(v):
    return f'{v:+.2f}'.replace('-','−')


def finish(fig,name):
    fig.savefig(FIG/f'{name}.pdf',metadata={'Title':name,'Creator':'Ferguson Lab computational research'})
    fig.savefig(FIG/f'{name}.png',dpi=175)
    plt.close(fig)


def plot_orientation():
    direct=read(TAB/'balance_direct.tsv',dtype={'split':str})
    direct=direct[(direct.method=='other10')&direct.subset.isin(['both','opposed'])]
    summary=read(TAB/'orientation_balance.tsv.gz')
    summary=summary[(summary.method=='other10')&(summary.panel=='reserved')]
    rows=[]
    for key in ['both','opposed']:
        for arm in ['gain','loss']:
            q=direct[(direct.subset==key)&(direct.arm==arm)]
            assert len(q)==8
            for metric in ['T','M','H']:
                z=summary[(summary.arm==arm)&(summary.metric==key+'_'+metric)].set_index('sample')
                high=q[metric+'_hi'].mean()
                low=q[metric+'_lo'].mean()
                mean=z.at['mice','value']
                np.testing.assert_allclose(high-low,mean,atol=1.e-7)
                rows.append(dict(pattern=key,arm=arm,channel=metric,minimum_sites=q.n.min(),maximum_sites=q.n.max(),
                    preferred=high,partner=low,difference=mean,lo=z.at['mice','lo'],hi=z.at['mice','hi'],
                    CBM2=z.at['CBM2','value'],CBM3=z.at['CBM3','value']))
    data=pd.DataFrame(rows)
    write(data,TAB/'orientation_figure.tsv')
    fig=plt.figure(figsize=(12.5,7.2))
    fig.text(.044,.94,'Which strand carries more modified CG depends on the normal trajectory',
             fontsize=16.2,weight='bold')
    fig.text(.044,.896,'Two 8-week cerebella. Each pair compares the DNMT3A-favored strand with its partner. Separate P12 and adult controls define gain and loss.',
             fontsize=10.4,color=GREY)
    ylim=(-.62,4.55)
    left=fig.add_axes([.217,.205,.293,.545])
    right=fig.add_axes([.585,.205,.364,.545])
    body(left,(31,49.8),[33,36,39,42,45,48],ylim)
    body(right,(-4.75,11.9),[-4,-2,0,2,4,6,8,10],ylim,True)
    left.set_xlabel('Modified CG among valid calls (%)',labelpad=9,weight='bold')
    right.set_xlabel('Favored minus partner (percentage points)',labelpad=9,weight='bold')
    fig.text(.217,.81,'A   Total modification',weight='bold',fontsize=12.5)
    fig.text(.585,.81,'B   Strand differences',weight='bold',fontsize=12.5)
    left.legend(handles=[Line2D([0],[0],marker='o',ls='',color=CORE,ms=6,label='DNMT3A-favored'),
                         Line2D([0],[0],marker='o',ls='',mec=BASE,mfc=PAPER,ms=6,label='Partner')],
                loc='lower left',bbox_to_anchor=(-.025,1),borderaxespad=0,ncol=2,frameon=False,
                fontsize=9,columnspacing=1,handletextpad=.35)
    colors={'T':INK,'M':M,'H':H}
    labels={'T':'Total','M':'5mCG','H':'5hmCG'}
    right.legend(handles=[Line2D([0],[0],marker='o',ls='',color=colors[k],ms=6,label=labels[k]) for k in colors],
                 loc='lower left',bbox_to_anchor=(-.015,1),ncol=3,borderaxespad=0,frameon=False,
                 fontsize=9,columnspacing=1.5,handletextpad=.35)
    for ax in [left,right]:
        ax.axhline(2.02,color=GRID,lw=1.2)
        ax.axhline(3.15,color=GRID,lw=.55)
        ax.axhline(.66,color=GRID,lw=.55)
    def yfig(y):return .205+.545*(y-ylim[0])/(ylim[1]-ylim[0])
    for label,y in [('DNMT3A and TET favor the same strand',4.25),('DNMT3A and TET favor opposite strands',1.75)]:
        fig.text(.044,yfig(y),label,fontsize=10.5,weight='bold',va='center',bbox={'facecolor':PAPER,'edgecolor':'none','pad':1})
    for pattern,arm,y in [('both','gain',3.65),('both','loss',2.64),('opposed','gain',1.155),('opposed','loss',.145)]:
        sub=data[(data.pattern==pattern)&(data.arm==arm)].set_index('channel')
        row=sub.loc['T']
        fig.text(.044,yfig(y)+.009,'Normal '+arm,weight='bold',fontsize=10.1,va='center')
        fig.text(.044,yfig(y)-.016,f'{int(row.minimum_sites):,}–{int(row.maximum_sites):,} CpGs',fontsize=8.8,va='center',color=GREY)
        left.plot([row.partner,row.preferred],[y,y],lw=2.2,color='#adbac5',zorder=3)
        for x,col,mfc,dx,ha in [(row.partner,BASE,PAPER,-1 if row.preferred>row.partner else 1,
                                     'right' if row.preferred>row.partner else 'left'),
                           (row.preferred,CORE,CORE,1 if row.preferred>row.partner else -1,
                                     'left' if row.preferred>row.partner else 'right')]:
            left.plot(x,y,marker='o',ms=7,mec=col,mew=1.4,mfc=mfc,lw=0,zorder=5)
            left.text(x+dx*.53,y,f'{x:.1f}',ha=ha,va='center',color=col,weight='bold',fontsize=9,zorder=6)
        for channel,shift in [('T',.247),('M',0),('H',-.247)]:
            a=sub.loc[channel]
            v=y+shift
            col=colors[channel]
            right.plot([0,a.difference],[v,v],color=col,alpha=.23,lw=6.0,zorder=2,solid_capstyle='butt')
            right.errorbar(a.difference,v,xerr=[[a.difference-a.lo],[a.hi-a.difference]],
                           color=col,marker='o',ms=4.1,capsize=3.2,lw=1.25,zorder=4)
            if channel=='T':
                for mouse,offset in [('CBM2',.08),('CBM3',-.08)]:
                    right.plot(a[mouse],v+offset,marker='o',mfc=PAPER,mec=col,ms=3,lw=0,zorder=5)
            right.text(a.hi+.30,v,signed(a.difference),color=col,va='center',fontsize=8.9,weight='bold')
    fig.text(.044,.075,'Matched on the exact 8-base sequence and the other mouse’s total and 5hmCG in 10-point bins, chromosomes 5–19.',fontsize=9,color=GREY)
    fig.text(.044,.048,'Open circles in B show each mouse’s total. Whiskers are 95% genomic intervals. Counts span mice and four screens. Strand rates are unpaired across molecules.',fontsize=9,color=GREY)
    finish(fig,'orientation')


def plot_composition():
    x=read(TAB/'core_slopes.tsv.gz')
    cols=['T','H','share_weighted']
    groups=['stable','gain','loss']
    d=x[(x.model=='common')&(x.predictor=='TM')&(x.version=='primary')&x.group.isin(groups)&
        x['sample'].isin(['mice','CBM2','CBM3'])&x.outcome.isin(cols+['amount','composition'])]
    write(d,TAB/'composition_figure.tsv')
    fig=plt.figure(figsize=(12.5,7.25))
    fig.text(.042,.937,'Favorable TET substrates can have less 5hmCG and a larger 5hmCG share',fontsize=16.5,weight='bold')
    fig.text(.042,.888,'Slopes in percentage points per standard deviation of TET preference for 5mC substrates. The two panels use separate score scales.',fontsize=10.4,color=GREY)
    titles=['Modified CG per DNA call','5hmCG per DNA call','5hmCG share of modified CG']
    scales=[((-7.25,1.3),[-6,-4,-2,0]),((-3.4,2.25),[-3,-2,-1,0,1,2]),((-.65,4.4),[0,1,2,3,4])]
    colors=[INK,H,VIOLET]
    centers=[.272,.545,.819]
    for i,col in enumerate(cols):
        fig.text(centers[i],.799,titles[i],ha='center',weight='bold',fontsize=11.5,color=colors[i])
        for kind,bottom in [('dyad',.492),('strand',.169)]:
            ax=fig.add_axes([centers[i]-.117,bottom,.234,.229])
            limits,ticks=scales[i]
            body(ax,limits,ticks,(-.52,2.52),True)
            if i==0:
                ax.set_yticks([2,1,0],['Stable','Normal gain','Normal loss'])
                ax.tick_params(axis='y',length=0,pad=9,labelsize=10)
            for j,group in enumerate(groups):
                row=d[(d.kind==kind)&(d.group==group)&(d.outcome==col)].set_index('sample')
                v=row.loc['mice']
                col0=colors[i]
                y=2-j
                ax.plot([0,v.value],[y,y],color=col0,lw=7.2,alpha=.19,solid_capstyle='butt')
                ax.errorbar(v.value,y,xerr=[[v.value-v.lo],[v.hi-v.value]],color=col0,capsize=3.3,
                            marker='o',ms=4.8,lw=1.5,zorder=5)
                for sample,delta,marker in [('CBM2',.17,'^'),('CBM3',-.17,'v')]:
                    ax.plot(row.at[sample,'value'],y+delta,marker=marker,ms=4.1,mfc=PAPER,mec=col0,lw=0,zorder=5)
                # Place values on the side that leaves room inside the panel.
                txt=v.hi+.04*(limits[1]-limits[0])
                ax.text(txt,y,signed(v.value),va='center',color=col0,weight='bold',fontsize=9.3)
    fig.text(.042,.743,'A   Different CpGs in the same 500 bp tile',weight='bold',fontsize=11.1)
    fig.text(.042,.421,'B   Opposite strands of the same CpG',weight='bold',fontsize=11.1)
    handles=[Line2D([0],[0],color=INK,lw=1.4,marker='o',ms=4.2,label='Two-mouse mean and 95% genomic interval'),
             Line2D([0],[0],ls='',mec=INK,mfc=PAPER,marker='^',ms=4.8,label='CBM2'),
             Line2D([0],[0],ls='',mec=INK,mfc=PAPER,marker='v',ms=4.8,label='CBM3')]
    fig.legend(handles=handles,loc='upper right',bbox_to_anchor=(.967,.873),fontsize=8.8,ncol=3,frameon=False,
               handletextpad=.45,columnspacing=1.5)
    fig.text(.042,.067,'Whole cerebellum at 8 weeks. P12 and adult laboratory controls define the groups. Share slopes weight sites by the amount of modification.',fontsize=9,color=GREY)
    fig.text(.042,.04,'Intervals omit each of 19 autosomes in turn and hold the two mice fixed. Strand rates do not identify joint states on individual DNA molecules.',fontsize=9,color=GREY)
    finish(fig,'composition')


if __name__=='__main__':
    plot_orientation()
    plot_composition()
