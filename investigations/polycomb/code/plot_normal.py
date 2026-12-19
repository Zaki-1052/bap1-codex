# investigations/polycomb/code/plot_normal.py
"""Normal H3K27me1 development and the response to Bap1 loss on the same coordinates."""
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from plot_joint import AUB,BLUE,INK,PALE,QUIET,GOLD,TAB,plt,read,save,write
from plot_timing import panel

TERMS=['age','age_at_fixed_adult']
COLORS=[BLUE,AUB]
NAMES=['P94 minus P12','At fixed P94']
PANELS=['all','short','long','interior','sites']
TITLES=['All coding genes','Expressed <100 kb','Expressed ≥100 kb','Internal 25 kb blocks','Active H2AK119ub gains']


def source():
    def corrected(z):
        return z[(z.assignment=='ordered')&(z['mode']=='density')&
                 z.method.eq('observed')&z.term.isin(TERMS)].reset_index(drop=True)
    estimates=corrected(read(TAB/'normal_course_effects.tsv'))
    libraries=corrected(read(TAB/'normal_course_samples.tsv.gz'))
    actual=read(TAB/'normal_course_sites.tsv.gz')
    d=actual.loc[actual.population=='long',['id','chrom','change_normal','initial_normal','change_me1']].copy()
    assert len(d)==1471 and d.id.is_unique and d.notna().all().all()
    ref=estimates[estimates.population.eq('long')].set_index('term',verify_integrity=True)
    assert set(ref.index)==set(TERMS)
    d['late']=d.change_normal+d.initial_normal
    n=len(d)
    a=np.column_stack([np.ones(n),d.late])
    for label,col in [('normal','change_normal'),('bap1','change_me1')]:
        z=d[col].to_numpy()
        d[label+'_residual']=z-a@np.linalg.lstsq(a,z,rcond=None)[0]
        np.testing.assert_allclose(a.T@d[label+'_residual'],0.,atol=1.e-8)
    m=libraries[libraries.population.eq('long')].copy()
    assert m['sample'].nunique()==8 and len(m)==16
    t=estimates[estimates.population.isin(PANELS)].copy()
    assert len(t)==2*len(PANELS)
    return d,m,t,ref


def gene_panel(ax,x,y,color,estimate,partial):
    xv=x.to_numpy();yv=y.to_numpy()
    slope,intercept=np.polyfit(xv,yv,1)
    np.testing.assert_allclose(slope,estimate,atol=1.e-9)
    ax.axhline(0,color='#8297a8',lw=.65,zorder=0)
    ax.axvline(0,color='#8297a8',lw=.65,zorder=0)
    ax.scatter(xv,yv,s=11,alpha=.36,color=color,linewidths=0,rasterized=True)
    d=pd.DataFrame(dict(x=xv,y=yv,decile=pd.qcut(xv,10,labels=False)))
    summary=d.groupby('decile').agg(n=('x','size'),median=('x','median'),x=('x','mean'),y=('y','mean')).reset_index()
    ax.plot(summary.x,summary.y,color=GOLD,marker='o',markersize=5,lw=1.55,
            markeredgecolor='white',markeredgewidth=.7,zorder=4)
    label=f'Slope {slope:+.2f}   ·   r = {np.corrcoef(xv,yv)[0,1]:+.2f}'.replace('-','−')
    ax.text(.97,.96,label,ha='right',va='top',transform=ax.transAxes,color=INK,weight='bold',fontsize=10,
            bbox=dict(boxstyle='round,pad=.3',fc='white',ec='none',alpha=.88))
    ax.set_xlabel('Normal P94 minus P12'+('   ·   residual' if partial else ''))
    ax.set_ylabel('Adult mutant minus control'+('   ·   residual' if partial else ''))
    ax.margins(x=.065,y=.11)
    return summary.assign(estimate=estimate,term=TERMS[int(partial)])


def sample_panel(ax,m,estimates):
    # Center on the control mean only to illustrate the difference.
    # This subtraction is not a change to the fitted sample model.
    values=[]
    for j,term in enumerate(TERMS):
        p=m[m.term.eq(term)].copy()
        p=p.merge(read(TAB/'coding_me1_libraries.tsv')[['key','age','rep']],
                  left_on='sample',right_on='key',validate='1:1')
        p['shown']=p.coefficient-p.loc[p.condition.eq('ctrl'),'coefficient'].mean()
        for i,condition in enumerate(['ctrl','mut']):
            q=p[p.condition==condition].sort_values('rep')
            assert len(q)==4 and q.age.tolist()==['P63','P63','P78','P78']
            x=2.8*j+i
            avg=q.shown.mean()
            expected=0 if i==0 else estimates.at[term,'estimate']
            np.testing.assert_allclose(avg,expected,atol=1.e-9)
            ax.hlines(avg,x-.33,x+.33,color=INK,lw=1.7,zorder=2)
            for k,marker in enumerate(['o','s']):
                a=q.iloc[k*2:k*2+2]
                delta=np.array([-.23,-.08]) if k==0 else np.array([.08,.23])
                ax.scatter(x+delta,a.shown,s=50,color=COLORS[j],marker=marker,
                           edgecolors='white',linewidths=.6,zorder=3)
            values.append(q.assign(group_mean=avg,x_group=x))
    ax.axhline(0,color='#8097a5',lw=.8,ls='--',zorder=0)
    ax.set_xlim(-.65,4.45)
    ax.set_xticks([0,1,2.8,3.8],['Control','Mutant','Control','Mutant'])
    for j in range(2):
        ax.text((.5+2.8*j+.65)/5.1,-.17,NAMES[j],transform=ax.transAxes,ha='center',va='top',
                color=COLORS[j],weight='bold',size=10)
    ax.set_ylabel('Slope relative to control mean')
    ax.legend(handles=[Line2D([],[],marker=k,linestyle='none',color=QUIET,label=lab)
              for k,lab in [('o','P63'),('s','P78')]]+[Line2D([],[],color=INK,lw=1.7,label='Mean')],
              loc='lower left',bbox_to_anchor=(0,1.01),ncol=3,borderaxespad=0,frameon=False,fontsize=9)
    ax.margins(y=.15)
    return pd.concat(values,ignore_index=True)


def interval_panel(ax,t):
    labels=[]
    for i,(group,title) in enumerate(zip(PANELS,TITLES,strict=True)):
        r=t[t.population.eq(group)].set_index('term',verify_integrity=True)
        n=r.n.iat[0]
        labels.append(f'{title}\n{n:,}')
        for j,key in enumerate(TERMS):
            q=r.loc[key]
            y=4-i+.13*(1-2*j)
            ax.plot([q.low,q.high],[y,y],color=COLORS[j],lw=1.8,solid_capstyle='round')
            ax.plot(q.estimate,y,'o',markersize=6,markeredgecolor='white',markeredgewidth=.6,color=COLORS[j])
    ax.axvline(0,color='#8097a5',lw=1.,zorder=0)
    for i in range(4):
        ax.axhline(i+.5,lw=.6,color=PALE,zorder=-1)
    ax.set_yticks(np.arange(5)[::-1],labels,fontsize=9)
    ax.set_ylim(-.5,4.5)
    ax.tick_params(axis='y',length=0,pad=8)
    ax.spines['left'].set_visible(False)
    ax.set_xlabel('Difference in slopes   ·   mutant minus control')
    ax.legend(handles=[Line2D([],[],color=c,marker='o',lw=1.5,label=k,ms=5)
               for c,k in zip(COLORS,NAMES,strict=True)],loc='lower left',bbox_to_anchor=(0,1.01),ncol=2,
               borderaxespad=0,frameon=False,fontsize=9)


def run():
    d,m,t,ref=source()
    fig=plt.figure(figsize=(12.5,10.2))
    fig.text(.04,.965,'H3K27me1 in the developing cerebellum and after Bap1 loss',
             color=INK,size=18,weight='bold',va='top')
    fig.text(.04,.921,'The normal age contrast and adult genotype contrast use separate sets of mice.',
             color=QUIET,size=11,va='top')
    panel(fig,.04,.864,'A','Normal age change in 1,471 expressed long genes','Each point is one gene ≥100 kb. Orange shows decile means.')
    panel(fig,.54,.864,'B','The same genes at a fixed mature level','Both axes remove the linear association with normal P94 signal.')
    a=gene_panel(fig.add_axes([.103,.555,.35,.225]),d.change_normal,d.change_me1,BLUE,
                  ref.at['age','estimate'],False)
    b=gene_panel(fig.add_axes([.604,.555,.35,.225]),d.normal_residual,d.bap1_residual,AUB,
                  ref.at['age_at_fixed_adult','estimate'],True)
    panel(fig,.04,.448,'C','Individual H3K27me1 libraries','Each point gives a slope across the 1,471 long genes.')
    panel(fig,.54,.448,'D','Effects at different genomic scales','Intervals use four controls and four mutants.')
    u=sample_panel(fig.add_axes([.103,.164,.35,.181]),m,ref)
    interval_panel(fig.add_axes([.691,.164,.267,.181]),t)
    fig.text(.04,.065,'Normal P12 and P94 each have two male libraries. A and B use log₂ densities. D shows 95% library intervals with the normal contrast fixed.',
             size=9.3,color=QUIET)
    fig.text(.04,.039,'The blocks are centered within 1,451 genes. The active sites use 4,001 bp windows around adult H2AK119ub gains.',
             size=9.3,color=QUIET)
    write(d,TAB/'normal_plot_genes.tsv')
    write(pd.concat([a,b],ignore_index=True),TAB/'normal_plot_deciles.tsv')
    write(u,TAB/'normal_plot_individuals.tsv')
    write(t,TAB/'normal_plot_slopes.tsv')
    save(fig,'normal_course')


if __name__=='__main__':
    run()
