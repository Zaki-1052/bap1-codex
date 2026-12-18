# investigations/cell_identity/tracks.py
"""Spatial diagnostics. Direct per-library locus plots from 1 kb intervals."""
from figures import *
from matplotlib.patches import Rectangle

def render():
    left=118460000
    right=118496000
    def kb(x):
        return (x-118478211)/1000.
    fig,axes=plt.subplots(7,2,figsize=(12,10.4),sharex=True,
                          gridspec_kw={'wspace':.12,'hspace':.20,'height_ratios':[.47,1,1,1,1,1,1]})
    fig.suptitle('The largest losses of modified CG flank the Eomes gene body',
                 x=.11,ha='left',weight='bold',fontsize=16,y=.973)
    x=tab('locus_libraries.tsv.gz').query("region=='tile'").rename(columns={'signal':'y'})
    x=pd.concat([x,tab('ring_libraries.tsv').query("region=='tile'").rename(columns={'signal':'y'})])
    v=tab('locus_dna.tsv.gz').query("region=='tile'").rename(columns={'value':'y','sample_id':'track'})
    v['condition']=v.condition.map({'control':'ctrl','mutant':'mut'})
    data=pd.concat([x,v])
    data=data.loc[data.start.ge(left)&data.start.lt(right)]
    positions={'upstream':(118468000,118470000),'interior':(118480000,118486000),
               'downstream':(118486000,118488000)}
    for j,stage in enumerate(['P12','adult']):
        a=axes[0,j]
        a.set_title(['P12   ·   4 animals or libraries per group',
                     'Adult   ·   3–6 animals or libraries per group'][j],fontsize=10,pad=10)
        a.set(ylim=(0,1),yticks=[])
        a.arrow(0,.69,kb(118486132),0,width=.05,head_width=.25,head_length=.6,
                length_includes_head=True,color=gc)
        a.text(0,.98,'Eomes',fontsize=9,ha='left',color=gc)
        a.arrow(kb(118489099),.29,kb(118485558)-kb(118489099),0,width=.04,head_width=.2,head_length=.5,
                length_includes_head=True,color='#8064a0')
        a.text(kb(118489099)+.2,.26,'Gm33460',fontsize=8,ha='left',va='center',color='#8064a0')
    for k,(mark,title) in enumerate([('ac','H3K27ac'),('me3','H3K27me3'),('ub','H2AK119ub'),
                                     ('ring','RING1B'),('mc','5mCG (%)'),('hmc','5hmCG (%)')],start=1):
        m=data.loc[data.mark.eq(mark)]
        for j,stage in enumerate(['P12','adult']):
            ax=axes[k,j]
            for t,(a,b) in positions.items():
                ax.axvspan(kb(a),kb(b),color='#7eac99' if t=='interior' else '#deae53',alpha=.20,lw=0)
            ax.axvline(0,color='#587569',lw=.9,ls=':')
            ax.set_xlim(kb(left),kb(right))
            ax.set_ylim(0, m.y.max()*1.045 if mark!='mc' else 101)
            ax.yaxis.set_major_locator(mt.MaxNLocator(3))
            if j==0:ax.set_ylabel(title)
            else:ax.tick_params(labelleft=(mark=="ring"))
            grid(ax,'y')
            if mark=='ring' and stage=='P12':
                ax.set_yticks([]);ax.set_ylabel('RING1B')
                ax.text(.5,.5,'No P12 RING1B comparison',transform=ax.transAxes,ha='center',color='#506375',bbox=dict(facecolor='white',edgecolor='none'))
                continue
            for cond,color in [('ctrl',ctl),('mut',mut)]:
                d=m.loc[m.stage.eq(stage)&m.condition.eq(cond)]
                assert len(d)>0
                values=d.pivot(index='start',columns='track',values='y').reindex(np.arange(left,right,1000))
                ix=kb(values.index+500)
                ax.plot(ix,values,lw=.6,color=color,alpha=.25)
                ax.plot(ix,values.mean(axis=1),lw=1.5,color=color)
    for ax in axes[-1]:
        ax.set_xlabel('Distance from Eomes TSS (kb)')
    fig.legend(handles=[*legend([ctl,mut],['Control','Mutant']),
                        Rectangle((0,0),1,1,fc='#deae53',alpha=.4,label='Flanks'),
                        Rectangle((0,0),1,1,fc='#7eac99',alpha=.4,label='Interior')],
               loc='lower center',bbox_to_anchor=(.5,.026),ncol=4,frameon=False)
    fig.text(.50,.011,'Thin lines show libraries. Thick lines show group means in 1 kb bins. Histone and RING1B units are assay specific.',
             ha='center',size=9)
    figsave(fig,'tracks')
if __name__=='__main__':render()
