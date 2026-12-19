# investigations/polycomb/code/plot_redistribution.py
"""Compare pooled and position-specific H3K27me3 changes and show all library shares."""
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from me1_within import inputs
from plot_joint import AUB,BLUE,INK,PALE,QUIET,GOLD,TAB,plt,read,save,write
from plot_timing import panel
from within_influence import assignments,gene_terms

GROUP=['inner','near','outer','gene']
SIZE=[3330,3068,2418,1451]
LABEL=['1–2 kb','3–10 kb','11–50 kb','Gene interiors']
AGES=['early','adult']
POSITION='#116a79'
AMOUNT='#94b7c9'
STYLES={'early':('o',BLUE,'P12'),'adult':('s',AUB,'Adult')}


def collect():
    def side(suffix):
        a=read(TAB/f'side_contribution_{suffix}.tsv')
        return a[(a.scope=='complete')&(a.region==a['where'])].copy()
    a=side('effects')
    b=read(TAB/'within_contribution_initial_summary.tsv')
    b=b[(b.match=='sequence')&(b.subset=='all')].rename(columns={'outcome':'age','genes':'loci'})
    cols=['region','age','metric','loci','estimate','chr_lo','chr_hi','any_zero','zero']
    q=pd.concat([a[cols],b.assign(region='gene')[cols]],ignore_index=True)
    q=q[(q.zero=='carry')&q.metric.isin(['within','amount','total'])]
    assert len(q)==36
    z=q.pivot(index=['region','age'],columns='metric',values='estimate')
    np.testing.assert_allclose(z['within']+z.amount,z.total,atol=1e-10)
    assert (z<0).all().all()
    fixed=pd.concat([side('fixed'),read(TAB/'within_contribution_fixed.tsv').assign(region='gene')],ignore_index=True)
    fixed=fixed[fixed.method.eq('half')].drop(columns=['scope','where'])
    assert len(fixed)==12
    assert fixed[fixed.age.eq('early')].set_index('region').loc[GROUP,'n'].to_list()==SIZE
    # Rebuild the all-gene position shares for display from separate arm weights,
    # including every control and mutant. The three original summit series have
    # a per-library output that can be used directly.
    samples=read(TAB/'side_redistribution_samples.tsv.gz')
    selected=samples[(samples.scope=='complete')&(samples.other=='none')&(samples.zero=='half')]
    cols=['sample','collection','condition','measure','age','region','n']
    libraries=[selected[cols]]
    d,y,meta,_,_=inputs('map30','initial')
    w=assignments(d)
    g,sums=gene_terms(d,w)
    assert len(g)==SIZE[-1]
    for age in AGES:
        exposures=sums(w[:,:,None]*y[age][:,None,:])
        total=exposures.sum(axis=1)
        high=np.divide(exposures[:,0],total,out=np.full_like(total,.5),where=total>0)
        avg=100.*np.average(high,weights=g.mass,axis=0)
        a=meta[age][['key','collection','condition']].rename(columns={'key':'sample'})
        libraries.append(a.assign(measure=avg,age=age,region='gene',n=len(g)))
    t=pd.concat(libraries,ignore_index=True)
    assert len(t)==64 and (t.groupby('sample').region.nunique()==4).all()
    h=t.groupby(['region','age','condition']).measure.agg(['mean','size'])
    assert h['size'].eq(4).all()
    u=h['mean'].unstack()
    v=fixed.set_index(['region','age']).loc[u.index]
    np.testing.assert_allclose(u.ctrl,v['first'],atol=1e-9)
    np.testing.assert_allclose(u.mut,v['second'],atol=1e-9)
    np.testing.assert_allclose(u.mut-u.ctrl,v.estimate,atol=1e-9)
    for item,data in [('parts',q),('fixed',fixed),('samples',t)]:
        write(data,TAB/f'redistribution_plot_{item}.tsv')
    print('Checked 12 decompositions, 16 library IDs and 64 shares.')
    print(t.groupby(['region','age']).measure.agg(['min','max']).round(2).to_string())
    return q,fixed,t


def decomposition(ax,d,age):
    t=d[d.age.eq(age)].pivot(index='region',columns='metric',values='estimate').loc[GROUP]
    lo,hi=d[(d.age==age)&(d.metric=='total')].set_index('region').loc[GROUP,['chr_lo','chr_hi']].to_numpy().T
    y=np.arange(len(t))[::-1]
    ax.barh(y,t['within'],color=POSITION,height=.48,label='Position within loci')
    ax.barh(y,t.amount,left=t['within'],color=AMOUNT,height=.48,label='Amount from each locus')
    for i,r in enumerate(t.itertuples()):
        y0=y[i]
        for mid,val,color in [(.5*r.within,r.within,'white'),(r.within+.5*r.amount,r.amount,INK)]:
            ax.text(mid,y0,f'{val:.2f}'.replace('-','−'),color=color,ha='center',va='center',
                    fontsize=6.5 if abs(val)<.075 else 9.4,weight='bold')
        ax.plot([lo[i],hi[i]],[y0-.31]*2,lw=1.2,color=INK)
        ax.scatter([r.total],[y0-.31],s=16,c=INK,zorder=5)
    ax.axvline(0,color=QUIET,lw=.75)
    ax.set_xlim(-.71,.014)
    ax.set_ylim(-.62,3.57)
    ax.set_xticks(np.arange(-.7,.05,.1))
    ax.set_yticks(y,[f'{tag}  ({n:,})' for tag,n in zip(LABEL,SIZE,strict=True)])
    ax.set_xlabel('Change in log₂(high / low) H3K27me3',labelpad=6)
    ax.tick_params(axis='y',length=0,pad=5)
    ax.spines['left'].set_visible(False)
    ax.grid(axis='x',lw=.65,c=PALE)
    ax.set_axisbelow(True)


def estimates(ax,d):
    ax.axvline(0,lw=.85,c=QUIET)
    for label,offset in [('early',.155),('adult',-.155)]:
        marker,color,legend=STYLES[label]
        selected=d[d.age.eq(label)].set_index('region').loc[GROUP]
        for j,r in enumerate(selected.itertuples()):
            y=3-j+offset
            ax.plot([r.low,r.high],[y]*2,lw=1.5,color=color,solid_capstyle='round')
            ax.scatter([r.estimate],[y],s=42,c=color,edgecolors='white',linewidths=.6,zorder=5,marker=marker)
    ax.set_xlim(-4.55,1.)
    ax.set_xticks([-4,-3,-2,-1,0,1])
    ax.set_ylim(-.55,3.56)
    ax.set_yticks(range(3,-1,-1),LABEL)
    ax.set_xlabel('Mutant minus control (percentage points)',labelpad=6)
    ax.tick_params(axis='y',length=0,pad=5)
    ax.spines['left'].set_visible(False)
    ax.grid(axis='x',lw=.65,c=PALE)
    ax.set_axisbelow(True)


def library_plot(ax,d):
    ax.axhline(50,lw=.85,c=QUIET)
    for stage,shift in [('early',-.214),('adult',.214)]:
        marker,color,_=STYLES[stage]
        for j,region in enumerate(GROUP):
            pos=d[(d.region==region)&(d.age==stage)]
            for gt,extra in [('ctrl',-.086),('mut',.086)]:
                z=pos[pos.condition==gt].measure.to_numpy()
                assert len(z)==4 and np.isfinite(z).all()
                x=j+shift+extra
                ax.plot([x-.06,x+.06],[np.mean(z)]*2,lw=1.45,c=INK,zorder=2)
                ax.scatter(x+np.linspace(-.058,.058,4),z,s=23,marker=marker,
                           edgecolors=color if gt=='ctrl' else 'white',
                           facecolors='white' if gt=='ctrl' else color,linewidths=.9 if gt=='ctrl' else .5,zorder=4)
    assert d.measure.between(41.4,52.5).all()
    ax.set_ylim(41,53)
    ax.set_yticks([42,44,46,48,50,52])
    ax.set_xlim(-.53,3.53)
    ax.set_xticks(range(4),['1–2 kb','3–10 kb','11–50 kb','Gene interiors'])
    ax.set_ylabel('H3K27me3 on high side (%)')
    ax.grid(axis='y',lw=.65,c=PALE)
    ax.set_axisbelow(True)


def run():
    parts,fixed,samples=collect()
    fig=plt.figure(figsize=(13.3,9.8))
    fig.text(.032,.978,'After Bap1 loss, a higher H3K36me2 response predicts a smaller share of H3K27me3',
             va='top',fontsize=16,weight='bold')
    fig.text(.032,.938,'Mouse cerebellum   ·   High and low refer to the adult H3K36me2 genotype difference on two sides of one summit or within the same gene.',
             va='top',fontsize=10.3,color=QUIET)
    panel(fig,.032,.882,'A','Adult H3K27me3 response','Each bar shows the two contributions to the pooled contrast.')
    panel(fig,.533,.882,'B','Adult minus P12 response','Black points and 95% chromosome intervals give the total.')
    keys=[Patch(facecolor=POSITION,label='Preference within loci'),Patch(facecolor=AMOUNT,label='Relative amount from each locus')]
    fig.legend(handles=keys,ncol=2,loc='center',bbox_to_anchor=(.5,.795),frameon=False,fontsize=10,
               handlelength=1.3,columnspacing=2.)
    decomposition(fig.add_axes([.158,.548,.32,.217]),parts,'adult')
    decomposition(fig.add_axes([.651,.548,.32,.217]),parts,'adult_minus_early')
    panel(fig,.032,.431,'C','Individual libraries with fixed genomic weights','Each pair of columns shows controls then mutants. Lines give means.')
    panel(fig,.533,.431,'D','Change in share with fixed genomic weights','Bars give 95% intervals from the sex and collection models.')
    marks=[]
    for age in AGES:
        shape,color,label=STYLES[age]
        for gt in ['control','mutant']:
            marks.append(Line2D([],[],color=color,marker=shape,linestyle='none',markersize=6,
                         markerfacecolor='white' if gt=='control' else color,label=label+' '+gt))
    fig.legend(handles=marks,loc='center',bbox_to_anchor=(.5,.348),frameon=False,ncol=4,fontsize=10,
               handlelength=1.3,handletextpad=.4,columnspacing=2.)
    library_plot(fig.add_axes([.083,.138,.385,.179]),samples)
    estimates(fig.add_axes([.632,.138,.337,.179]),fixed)
    fig.text(.032,.054,'Each age includes four control and four mutant libraries. Distances are measured in 1 kb tiles from active H2AK119ub gain summits.',
             fontsize=9.6,color=QUIET)
    fig.text(.032,.029,'Parentheses give the numbers of weighted summits or genes. The gene comparison uses internal 25 kb blocks and does not require a called H2AK119ub gain.',
             fontsize=9.6,color=QUIET)
    save(fig,'redistribution')


if __name__=='__main__':
    run()
