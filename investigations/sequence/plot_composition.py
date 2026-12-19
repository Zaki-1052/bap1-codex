# investigations/sequence/plot_composition.py
"""Show why a TET-favored sequence can have less 5hmCG in adult cerebellum."""
from common import *
from graphics import *
import re
HERE=Path(__file__).resolve().parent
FIG=HERE/'figures'
TAB=HERE/'results'
GROUPS={'gain':('Gain','#166d70'),'loss':('Loss','#854690'),'stable':('Stable','#596b7d')}
TERMS={'H':('Observed',HMC),'amount':('From total',TOTAL),'remainder':('Remainder','#bd6b22')}
BORDER='#a8b4bd'


def load_data():
    data=pd.concat([read(TAB/f'decomposed_{label}.tsv.gz') for label in ['lab','He']],ignore_index=True)
    d=data[(data.feature=='TM')&data.series.isin(['lab','He'])&data.component.isin(
        ['T','H','amount','remainder','sample1_H','sample2_H'])].copy()
    keep=d.group.str.fullmatch('(loss|stable|gain)(_C[0-9]+|_ac_loss)?')
    d=d[keep].copy()
    idx=['series','group','effect','tiles_min','tiles_max','dyads_min','dyads_max']
    v=d.pivot(index=idx,columns='component',values='value')
    np.testing.assert_allclose(v.H,v.amount+v.remainder,atol=1.e-8)
    np.testing.assert_allclose(v.H,(v.sample1_H+v.sample2_H)/2,atol=1.e-8)
    w=d.query("effect in ['P12_ctrl','adult_ctrl','adult_mut','adult','He7','He79']").copy()
    w['direction']=w.group.str.split('_').str[0]
    w['band']=pd.to_numeric(w.group.str.extract('_C([0-9]+)',expand=False))
    w['midpoint']=w.band+5
    w['k27ac_lower']=w.group.str.endswith('_ac_loss')
    write(w,TAB/'figure_composition.tsv',float_format='%.10g')
    # Four individual laboratory pools, each averaged over the assignments
    # in which that sample entered the held-out controls.
    pools=read(TAB/'lab_effects.tsv.gz')
    f=pools[(pools.group.isin(GROUPS))&(pools.feature=='TM')&(pools.model=='common')&
        (pools.effect=='adult_ctrl')&(pools.outcome=='H')&(pools.version=='primary')]
    assert len(f)==3
    np.testing.assert_allclose(f[['F1','F2','M1','M2']].mean(1),f.value,atol=1.e-8)
    write(f,TAB/'figure_control_pools.tsv')
    return w,f


def small_labels(ax,y,val,color):
    dx=.20 if val>=0 else -.20
    ax.text(val+dx,y,f'{val:+.2f}'.replace('-','−'),color=color,ha='left' if val>=0 else 'right',
            va='center',fontsize=8.7,fontweight='bold')


def breakdown(ax,d):
    panel(ax,'A','What contributes to the observed 5hmCG slope?')
    x=d[d.effect=='adult_ctrl'].set_index(['group','component'])
    for j,g in enumerate(['stable','gain','loss']):
        for k,(col,(tag,color)) in enumerate(TERMS.items()):
            r=x.loc[g,col]
            y=j*1.08+(.255*(k-1))
            ax.plot([0,r.value],[y,y],lw=5,solid_capstyle='butt',color=color)
            ax.plot([r.lo,r.hi],[y,y],color=INK,lw=1.15)
            small_labels(ax,y,r.value,color)
    ax.set(yticks=np.arange(3)*1.08,yticklabels=['Stable','Gain','Loss'],xlim=(-5.2,2.95),ylim=(2.71,-1.0))
    ax.axvline(0,c=BORDER,lw=.7,zorder=0)
    ax.set_xlabel('Adult control 5hmCG (points per score SD)')
    ax.set_axisbelow(True);ax.grid(axis='x',color=GRID,lw=.5)
    line_legend(ax,list(TERMS.values()),loc='upper left',columns=3,fontsize=8.5)


def controls(ax,d,f):
    panel(ax,'B','Stable and loss groups separate in TAB-seq')
    ordered=['stable','gain','loss']
    for i,key in enumerate(ordered):
        tag,color=GROUPS[key]
        data=d[d.group==key].set_index(['effect','component'])
        for j,sample in enumerate(['adult_ctrl','He7','He79']):
            pts=f[f.group==key][['F1','F2','M1','M2']].to_numpy()[0] if j==0 else np.array([
                   data.at[(sample,t),'value'] for t in ['sample1_H','sample2_H']])
            center=j+(i-1)*.225
            row=data.loc[sample,'H']
            np.testing.assert_allclose(pts.mean(),row.value,atol=1.e-7)
            ax.scatter(center+np.linspace(-.064,.064,len(pts)),pts,c=color,s=26,lw=.45,edgecolor='white',zorder=4)
            ax.plot([center-.086,center+.086],[row.value]*2,color=color,lw=2,zorder=3)
    zero(ax);reference(ax)
    ax.set(xticks=range(3),xticklabels=['Adult control\nevoC','7 weeks\nTAB-seq','79 weeks\nTAB-seq'],
           ylabel='5hmCG (points per score SD)',ylim=(-4.35,2.5),xlim=(-.49,2.49),yticks=[-4,-3,-2,-1,0,1,2])
    points_legend(ax,[GROUPS[k] for k in ordered],loc='upper right',columns=3,fontsize=8.6)


def curves(ax,d,typ):
    if typ=='H':panel(ax,'C','Control DNA at similar regional levels')
    else:panel(ax,'D','How Bap1 loss changes the sequence effect')
    sample='adult_ctrl' if typ=='H' else 'adult'
    frame=d[(d.effect==sample)&(d.component=='H')&d.midpoint.notna()]
    for k in ['stable','gain','loss']:
        z=frame[frame.direction==k].sort_values('midpoint')
        assert z.tiles_min.min()>=200
        c=GROUPS[k][1]
        ax.plot(z.midpoint,z.value,'o-',c=c,lw=1.65,ms=4)
        ax.vlines(z.midpoint,z.lo,z.hi,color=c,lw=1.15)
    ax.set_xlabel('Modified CG in separate adult control pools (%)')
    ax.set(xlim=(0,100),xticks=np.arange(0,101,20))
    zero(ax);reference(ax)
    line_legend(ax,[GROUPS[k] for k in ['stable','gain','loss']],loc='upper left',columns=3,fontsize=8.7)
    if typ=='H':
        ax.set(ylim=(-5.85,3.4),yticks=[-5,-4,-3,-2,-1,0,1,2],ylabel='Control 5hmCG (points per score SD)')
    else:
        ax.set(ylim=(-1.25,2.63),yticks=[-1,-.5,0,.5,1,1.5,2],
               ylabel='Mutant − control slope (points per SD)')


def main():
    d,f=load_data()
    fig,axs=plt.subplots(2,2,figsize=(11.4,8.45))
    fig.subplots_adjust(left=.084,right=.98,bottom=.16,top=.84,hspace=.59,wspace=.31)
    fig.text(.025,.974,'TET-favored CpGs can have less 5hmCG where total modification normally falls',
             fontsize=14.1,fontweight='bold',va='top')
    fig.text(.025,.932,'Mouse cerebellum  •  Nearby CpGs in the same 500 bp window  •  Higher score means more favorable oxidation in vitro',
             fontsize=10,color=SOFT,va='top')
    breakdown(axs[0,0],d)
    controls(axs[0,1],d,f)
    curves(axs[1,0],d,'H')
    curves(axs[1,1],d,'difference')
    lines=['Normal gain and loss require ≥20 percentage points of change from P12 to adult. Stable windows change by ≤5 points.',
           'At least 80,315 gain, 15,601 loss and 877,403 stable windows per evoC split. Dots in B show four pools and two mice per external age.',
           'Lines in C and D join 10-point bins of control DNA. Intervals omit one autosome at a time. The score does not measure tissue TET activity.']
    for i,s in enumerate(lines):
        fig.text(.025,.075-i*.024,s,fontsize=8.6,color=SOFT,va='top')
    save(fig,FIG/'composition')


if __name__=='__main__':main()
