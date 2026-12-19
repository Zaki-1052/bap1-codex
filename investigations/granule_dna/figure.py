# investigations/granule_dna/figure.py
"""Observed differences across age in granule cells and the lab, keeping series separate."""
from common import *
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

BASE=Path(__file__).resolve().parent
TAB=BASE/'results'
FIG=BASE/'figures'
NAVY='#192b40'
GRAY='#536c85'
BLUE='#126498'
RED='#b64a2a'
GREEN='#00766d'
PURPLE='#6b389e'
TASKS=['main','r1','r2','lane1','lane2','earliest','latest','short','long','high_quality','last_copy']
TITLES=['Primary','Read 1','Read 2','Lane 1','Lane 2','Earlier cycles','Later cycles','<250 bp','250–600 bp','Quality ≥30','Last duplicate']
plt.rcParams.update({'font.size':10,'axes.labelcolor':NAVY,'text.color':NAVY,'xtick.color':NAVY,
    'ytick.color':NAVY,'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':GRAY,
    'axes.linewidth':.65,'axes.titlesize':11,'pdf.fonttype':42,'svg.fonttype':'none'})


def format_axes(ax,title):
    ax.grid(axis='y',lw=.55,color='#d8e1e8')
    ax.set_axisbelow(True)
    ax.set_title(title,loc='left',weight='bold',pad=11)
    ax.tick_params(labelsize=9,length=3)


def values():
    items=[]
    for name in TASKS:
        d=read(TAB/f'all/{name}.tsv.gz')
        source=read(TAB/f'all/{name}_coverage.tsv.gz')
        for group in ['gain','loss','gain_minus_loss']:
            for method,metric,cov in [('aligned','gap','paired1'),('score','A','paired1'),('score','A','same1')]:
                for mark in ['T','M','H'] if cov=='same1' else ['T']:
                    subset=d[(d['group']==group)&(d.method==method)&(d.endpoint==metric)&(d.coverage==cov)&(d.assay==mark)]
                    assert len(subset)==3
                    by=subset.set_index('stage')
                    np.testing.assert_allclose(by.at['P21','value']-by.at['P7','value'],by.at['change','value'],atol=1e-8)
                    for k,r in by.iterrows():
                        obs=source[(source.group==group)&(source.method==method)&(source.coverage==cov)&(source.assay==mark)]
                        if group!='gain_minus_loss':assert len(obs)==4 and (obs.n>=obs.minimum).all()
                        items.append(dict(mode=name,group=group,method=method,coverage=cov,assay=mark,
                             measure=metric,stage=k,value=r.value,lo=r.lo,hi=r.hi,
                             n_min=obs.n.min(),n_max=obs.n.max()))
    checks=pd.DataFrame(items)
    write(checks,TAB/'figure_checks.tsv',float_format='%.11g')
    return checks


def gap(ax,d):
    format_axes(ax,'A   Difference between strands')
    g=d[(d['mode']=='main')&d.method.eq('aligned')]
    for group,c,sign in [('gain',GREEN,1),('loss',PURPLE,-1)]:
        y=g[g.group.eq(group)].set_index('stage').loc[['P7','P21']]
        shifts=np.array([0.,1.])-.035*sign
        ax.plot(shifts,y.value,color=c,lw=1.4)
        ax.errorbar(shifts,y.value,yerr=[y.value-y.lo,y.hi-y.value],fmt='o',color=c,capsize=3,ms=5)
        for i,value in enumerate(y.value):
            ax.text(shifts[i],value+.79*sign,f'{value:+.2f}'.replace('-','−'),ha='center',
                va='bottom' if sign>0 else 'top',fontsize=9.3,weight='bold',color=c)
    ax.axhline(0,color=GRAY,ls='--',lw=.7)
    ax.set(xticks=[0,1],xticklabels=['P7','P21'],xlim=(-.25,1.25),ylim=(-5.4,10.4),
           ylabel='Favored minus other side (points)')
    ax.text(.03,.91,'Normal gain',color=GREEN,weight='bold',transform=ax.transAxes)
    ax.text(.03,.81,'Normal loss',color=PURPLE,weight='bold',transform=ax.transAxes)


def checks(ax,d):
    format_axes(ax,'B   Change in gap at gains minus losses')
    v=d[d.method.eq('aligned')&d.stage.eq('change')&d.group.eq('gain_minus_loss')].set_index('mode').loc[TASKS]
    for j,r in enumerate(v.itertuples()):
        y=len(v)-j
        ax.hlines(y,r.lo,r.hi,color=BLUE,lw=1.6)
        ax.scatter(r.value,y,s=39 if j==0 else 24,color=NAVY if j==0 else BLUE,ec='white',lw=.6,zorder=4)
    ax.set(yticks=np.arange(len(v),0,-1),yticklabels=TITLES,ylim=(.35,len(v)+.65),xlim=(6.8,14.7),xlabel='P21 minus P7 (percentage points)')
    ax.axvline(v.value.iloc[0],ls=':',color=GRAY,lw=.85)


def components(ax):
    format_axes(ax,'C   Sequence association at common gain sites')
    src=read(TAB/'shared_ages.tsv')
    q=src[(src['group']=='gain')&src.minimum.eq(1)&src.rule.eq('slope')]
    assert q.n_min.eq(45258).all() and q.n_max.eq(47642).all()
    for k,(field,color,label) in enumerate([('T',NAVY,'Total'),('M',RED,'5mCG'),('H',BLUE,'5hmCG')]):
        d=q[q.field==field].set_index('effect').loc[['Laas_age','evoC_age']]
        steps=np.array([0.,1.])+.21*(k-1)
        ax.errorbar(steps,d.estimate,yerr=[d.estimate-d.lo,d.hi-d.estimate],fmt='o',ms=6,color=color,lw=1.6,capsize=3,label=label)
        for at,r in zip(steps,d.itertuples()):
            ax.text(at,r.hi+.25,f'{r.estimate:.2f}',ha='center',weight='bold',color=color,fontsize=9)
    ax.set(xticks=[0,1],xticklabels=['P7 to P21\nBS and OxBS','P12 to adult\nevoC controls'],
           yticks=[0,1,2,3,4,5,6,7],ylim=(0,7.55),xlim=(-.51,1.52),ylabel='Change in strand slope (points per SD)')
    ax.legend(loc='upper center',ncol=3,fontsize=9,handletextpad=.35,columnspacing=.95,frameon=False)


def main():
    FIG.mkdir(exist_ok=True)
    v=values()
    print('matplotlib',matplotlib.__version__)
    fig=plt.figure(figsize=(14.5,6.15))
    fig.text(.04,.922,'Control DNA changes during cerebellar maturation differ by strand',fontsize=18,weight='bold')
    fig.text(.04,.863,'P7 progenitor-enriched and P21 granule preparations   •   One library per age and chemistry   •   Genomic intervals condition on these samples',color=GRAY,fontsize=11)
    gap(fig.add_axes([.071,.342,.213,.399]),v)
    checks(fig.add_axes([.402,.342,.213,.399]),v)
    components(fig.add_axes([.711,.342,.257,.399]))
    notes=['A and B use ordinary bisulfite sequencing. Both reference scores favor the same strand. Normal gains and losses were defined in separate P12 and adult controls.',
           'Both strands are covered at 96,975–102,337 CpGs in gains and 18,419–19,353 in losses across four screens. Technical restrictions change the contributing sites.',
           'C compares 45,258–47,642 gain CpGs covered by both studies. The slope measures association with the DNMT3A sequence score after adjustment for other scores.',
           'Bars show 95% leave-one-autosome-out intervals. Different ages, preparations and chemistries prevent ordering these cohorts as one continuous developmental series.']
    for j,s in enumerate(notes):fig.text(.04,.16-.036*j,s,color=GRAY,fontsize=9.4)
    for ext in ['pdf','svg','png']:fig.savefig(FIG/('development.'+ext),dpi=170)
    print('Figure and technical audit table complete')


if __name__=='__main__':main()
