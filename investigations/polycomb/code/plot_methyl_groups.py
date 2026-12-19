# investigations/polycomb/code/plot_methyl_groups.py
"""The two methylation changes separate H3K27me3 from the response of nuclear RNA."""
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from plot_joint import TAB,read,write,save,plt,simple,INK,QUIET,BLUE,AUB,PALE,GOLD
from plot_timing import panel
from methyl_readouts import ARM

FIRST='#1f516c'
SECOND='#bd5913'
MAIN='lowM_highK_minus_highM_lowK'


def read_site(study):
    scores=read(TAB/f'methyl_disjoint_{study}_effects.tsv')
    arm=read(TAB/f'methyl_disjoint_{study}_samples.tsv.gz')
    q=scores.query("mode!='unique' and scale=='meanlog'")
    x=arm.query("mode!='unique' and scale=='meanlog'")
    assert q.assignments.eq(288).all() and q.split.eq(-1).all()
    for name in ['adult','rna_25kb']+(['gene_RNA'] if study=='genes' else []):
        z=q[q.outcome.eq(name)].set_index('contrast')
        vals=z.loc[ARM].estimate.to_numpy()
        for tag,dose in [('K_average',[-.5,.5,-.5,.5]),('M_average',[-.5,-.5,.5,.5])]:
            np.testing.assert_allclose(np.asarray(dose)@vals,z.at[tag,'estimate'],atol=1.e-8)
        sites=x[x.outcome.eq(name)].groupby(['contrast','condition']).log_level.mean().unstack()
        v=sites['mut']-sites['ctrl']
        np.testing.assert_allclose(v.loc[ARM],vals,atol=1.e-8)
        print(study,name,'arm estimates',np.round(vals,4),flush=True)
    return q


def groups(ax,d,key):
    simple(ax)
    z=d[d.outcome.eq(key)].set_index('contrast').loc[ARM]
    for i,(level,color) in enumerate([('Lower',FIRST),('Higher',SECOND)]):
        t=z.iloc[2*i:2*i+2]
        x=np.array([0.,1.])
        y=t.estimate.to_numpy()
        ax.plot(x,y,color=color,lw=2.15,marker='o',ms=8.8,markeredgecolor='white',mew=.8,
                label=level+' H3K27me1 change',zorder=5)
        for j,v in enumerate(y):
            ax.annotate(f'{v:+.3f}'.replace('-','−'),(j,v),xytext=(10 if j else -10,0),
                   textcoords='offset points',ha='left' if j else 'right',va='center',
                   color=color,fontsize=10.5,weight='bold')
    ax.set_xlim(-.48,1.48)
    if key=='adult':
        ax.set_ylim(.42,1.12);ax.set_yticks([.5,.7,.9,1.1])
    else:
        ax.set_ylim(-.445,-.105);ax.set_yticks([-.4,-.3,-.2])
    ax.set_xticks([0.,1.],['Lower','Higher'])
    ax.set_xlabel('H3K36me2 change',labelpad=5)
    ax.set_ylabel('Mean change in log₂ signal' if key=='adult' else 'Mean change in log₂ CPM',labelpad=6)
    if key=='adult':
        ax.legend(loc='upper center',bbox_to_anchor=(.5,1.25),ncol=2,frameon=False,fontsize=9.2,
                  handlelength=1.55,handletextpad=.5,columnspacing=1.35)


def nested(ax,d,g):
    rows=[]
    models=[(d,'adult','H3K27me3'),(d,'rna_25kb','25 kb RNA'),(g,'gene_RNA','Gene RNA')]
    ax.axvline(0,color='#7a8997',lw=1.1,zorder=0)
    for pos,(panel0,key,label) in enumerate(models):
        sub=panel0[panel0.outcome.eq(key)].set_index('contrast')
        for j,(contrast,color,desc) in enumerate([('M_average',SECOND,'H3K27me1'),('K_average',FIRST,'H3K36me2')]):
            t=sub.loc[contrast]
            point=2-pos+(.135 if j==0 else -.135)
            ax.plot([t.low,t.high],[point,point],color=color,lw=2.1,zorder=2,solid_capstyle='round')
            ax.scatter(t.estimate,point,s=51,color=color,zorder=3,edgecolor='white',linewidth=.7,
                    label=(desc+' high − low' if pos==0 else None))
            rows.append(dict(measurement=key,contrast=contrast,estimate=t.estimate,
                            lower=t.low,upper=t.high,genomic_low=t.chr_low,genomic_high=t.chr_high))
    ax.set_yticks([2,1,0],[a[2] for a in models])
    ax.set_ylim(-.47,2.47)
    ax.set_xlim(-.35,.19)
    ax.set_xticks([-.3,-.2,-.1,0.,.1])
    ax.grid(axis='x',lw=.7,color=PALE)
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y',length=0)
    ax.set_xlabel('Difference in the genotype effect, log₂ units',labelpad=6)
    ax.legend(loc='upper center',bbox_to_anchor=(.48,1.23),ncol=2,frameon=False,fontsize=9.0,
              handlelength=1.5,handletextpad=.4,columnspacing=1.1)
    return pd.DataFrame(rows)


def libraries(ax):
    d=read(TAB/'methyl_gene_age_libraries.tsv.gz')
    d=d[(d.contrast==MAIN)&(d.comparison=='held_adult')]
    a=read(TAB/'methyl_gene_age.tsv')
    check=a[(a.contrast==MAIN)&(a.subset=='held_adult')].set_index('age')
    assert len(d)==18 and d.public_name.is_unique
    simple(ax)
    for stage,(key,age) in enumerate([('p12','P11_P12'),('adult','adult')]):
        for x,(gt,color,title) in enumerate([('ctrl',BLUE,'Control'),('mut',AUB,'Mutant')]):
            y=d[(d.stage==key)&(d.condition==gt)].sort_values('public_name').observed.to_numpy()
            assert len(y)==(5 if stage==0 else 4)
            loc=stage+(.15 if x else -.15)
            ax.scatter(loc+np.linspace(-.073,.073,len(y)),y,color=color,s=47,edgecolors='white',
                       linewidth=.55,zorder=3,label=title if stage==0 else None)
            ax.plot([loc-.108,loc+.108],np.repeat(y.mean(),2),color=color,lw=1.3,zorder=2)
        text=f'Δ {check.at[age,"estimate"]:+.3f}'.replace('-','−')
        ax.text(stage,.047,text,ha='center',va='center',weight='bold',size=10.5)
    ax.legend(loc='upper center',bbox_to_anchor=(.5,1.23),ncol=2,frameon=False,fontsize=9.5,handletextpad=.35)
    ax.set_xlim(-.42,1.42);ax.set_ylim(-.34,.081)
    ax.set_yticks([-.3,-.2,-.1,0.])
    ax.set_xticks([0,1],['P11–12   (5 per group)','Adult   (4 per group)'])
    ax.set_ylabel('Gene RNA contrast, log₂ units')
    v=check.loc['adult_minus_early']
    detail=f'Age difference {v.estimate:+.3f}  [{v.individual_low:+.3f}, {v.individual_high:+.3f}]'
    ax.set_xlabel(detail.replace('-','−'),labelpad=6)
    return d


def run():
    d=read_site('main');g=read_site('genes')
    fig=plt.figure(figsize=(13.,10.))
    fig.text(.035,.98,'H3K27me1 and H3K36me2 changes have opposite associations with nuclear RNA',
             va='top',fontsize=15.7,weight='bold')
    fig.text(.035,.939,'Adult mutant minus control  ·  4,752 active H2AK119ub gains  ·  Four groups matched for local H2AK119ub, H3K27ac and other features',
             va='top',fontsize=10.1,color=QUIET)
    panel(fig,.033,.885,'A','Both higher changes predict less H3K27me3 gain',
          'H3K27me3 within 2 kb of each summit. Four libraries per genotype.')
    panel(fig,.536,.885,'B','The RNA response separates differently',
          'RNA in the 25 kb bin containing the summit. Four reserved libraries per genotype.')
    groups(fig.add_axes([.097,.554,.361,.206]),d,'adult')
    groups(fig.add_axes([.591,.554,.368,.206]),d,'rna_25kb')
    panel(fig,.033,.455,'C','Higher minus lower change in each mark',
        'Average over both levels of the other mark. Bars are 95% library intervals.')
    panel(fig,.536,.455,'D','Lower H3K27me1 with higher H3K36me2',
          'Gene RNA in this group minus the converse. Each dot is one library.')
    p=nested(fig.add_axes([.131,.136,.332,.209]),d,g)
    r=libraries(fig.add_axes([.606,.136,.344,.209]))
    fig.text(.035,.046,'Gene RNA uses one intragenic summit per expressed gene (760 genes). Δ is the adjusted mutant-minus-control difference.',
             size=9.4,color=QUIET)
    fig.text(.035,.020,'Higher and lower refer to changes relative to the median in each assignment. A smaller loss can fall above the median.',
             size=9.4,color=QUIET)
    write(p,TAB/'methyl_plot_contrasts.tsv')
    write(r,TAB/'methyl_plot_gene_libraries.tsv')
    save(fig,'methyl_groups')


if __name__=='__main__':
    run()

