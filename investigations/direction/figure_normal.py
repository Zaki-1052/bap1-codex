# investigations/direction/figure_normal.py
"""Independent normal strand contrasts, dissection summaries and discordant-pair tests."""
from common import *
from graphics import *

BASE=Path(__file__).resolve().parent
TAB=BASE/'results'
FIG=BASE/'figures'
GAIN='#136f6a'
LOSS='#824e93'
AGE=['7w','8w','79w']
ARMS={'gain':('Normal gain',GAIN),'loss':('Normal loss',LOSS)}
CASES=['both','opposed']


def get_figure():
    samples=pd.concat([read(TAB/f'strand_{tag}.tsv.gz') for tag in ['WGBS','nano']])
    d=samples.query("metric=='gap' and procedure=='other10' and class_name in @CASES and arm in ['gain','loss']").copy()
    assert len(d)==24 and not d.scarce.any() and (d.groupby(['class_name','age','arm']).size()==2).all()
    write(d,TAB/'figure_normal_mice.tsv')
    a=read(TAB/'atlas_orientation.tsv.gz',dtype={'source':str})
    keep=(a['mode']=='same_nucleus')&(a.category=='Granule')&a.source.str.contains('_')&a.class_name.eq('both')
    z=a[keep&a.quantity.eq('gap')]
    assert len(z)==42 and z.source.nunique()==14
    write(z,TAB/'figure_source_groups.tsv')
    rows=[]
    for cohort,name,group in [('WGBS','7w','7 weeks • WGBS'),('nano','T','8 weeks • nanopore'),
            ('granule','same_cell','Granule nuclei'),('WGBS','79w','79 weeks • WGBS')]:
        p=read(TAB/f'discordant_{cohort}.tsv.gz')
        for how in ['both','shift']:
            h=p[(p.rule==name)&p.metric.eq('by_exposure')&p.class_name.eq(how)&p.animal.eq('cross')]
            assert len(h)==1
            rows.append(h.assign(display=group))
    m=pd.concat(rows)
    write(m,TAB/'figure_discordance.tsv')
    return d,z,m


def draw_assay(ax,d,case,letter,title):
    panel(ax,letter,title)
    for k,name in enumerate(AGE):
        for arm,step in [('gain',-.16),('loss',.16)]:
            label,color=ARMS[arm]
            sub=d[(d.age==name)&(d.arm==arm)&(d.class_name==case)].sort_values('animal')
            at=k+step
            x=at+np.array([-.047,.047])
            ax.vlines(x,sub.lo,sub.hi,lw=1,color=color,zorder=3)
            ax.scatter(x,sub.value,s=33,color=color,ec='white',lw=.45,zorder=4)
            y=sub.value.mean()
            dy=.55 if y>=0 else -.47
            ax.text(at,(sub.hi.max() if y>=0 else sub.lo.min())+dy,
                  f'{y:+.1f}'.replace('-','−'),ha='center',va='bottom' if y>=0 else 'top',
                  c=color,fontsize=9.3,fontweight='bold')
    reference(ax);zero(ax)
    ax.set(xticks=range(3),xticklabels=['7 weeks\nWGBS','8 weeks\nNanopore','79 weeks\nWGBS'],
            xlim=(-.53,2.53),ylim=(-5.65,16.6),yticks=[-4,0,4,8,12,16],
            ylabel='Favored − opposite strand (points)')
    points_legend(ax,list(ARMS.values()),loc='upper right',columns=2,fontsize=8.9)


def draw_cells(ax,x):
    panel(ax,'C','Granule nuclei, same strand favored')
    z=x.pivot(index='source',columns='arm',values='value').sort_index()
    assert (z.gain>z.loss).all()
    i=np.arange(len(z))
    ax.vlines(i,z.loss,z.gain,color='#bbc6cc',lw=1.3,zorder=2)
    for col,(lab,color) in ARMS.items():
        ax.scatter(i,z[col],c=color,ec='white',s=33,lw=.45,zorder=3)
    zero(ax);reference(ax)
    x0=z.index.str.split('_').str[0]
    tags=x0.unique()
    for tag in tags[1:]:
        ax.axvline(i[x0==tag].min()-.5,color=GRID,lw=.8)
    ax.set(xticks=[i[x0==tag].mean() for tag in tags],xticklabels=tags,
           xlabel='Dissection  •  14 source groups, 96 granule nuclei',
           ylabel='Favored − opposite strand (points)',ylim=(-10.5,17),yticks=[-8,-4,0,4,8,12,16])
    points_legend(ax,list(ARMS.values()),loc='upper left',columns=2,fontsize=8.7)


def draw_odds(ax,m):
    panel(ax,'D','Which strand has the only modified call?')
    names=m.display.unique().tolist()
    for tag,dy,color,label in [('both',.12,INK,'Aligned preferences'),('shift',-.12,'#969fad','Shifted 21 bp')]:
        data=m[m.class_name==tag].set_index('display').loc[names]
        x=np.arange(4)+dy
        ax.hlines(x,data.lo,data.hi,lw=1.4,color=color)
        ax.scatter(data.value,x,color=color,s=30,lw=.4,edgecolor='white',zorder=3)
        if tag=='both':
            for j,r in enumerate(data.itertuples()):
                ax.text(r.hi+.04,x[j],f'{r.value:.2f}',va='center',ha='left',fontsize=9.1,c=color)
    ax.axvline(0,color=SOFT,ls=(0,(3,3)),lw=.8,zorder=0)
    ax.set(yticks=range(4),yticklabels=names,xlim=(-.36,2.2),ylim=(3.62,-1.18),
        xlabel='Orientation odds in gain vs loss regions (log₂)')
    ax.set_axisbelow(True);ax.grid(axis='x',lw=.48,color=GRID)
    points_legend(ax,[('Same strand favored',INK),('Shifted 21 bp','#969fad')],loc='upper left',
              columns=2,fontsize=8.4)


def figure():
    d,z,m=get_figure()
    fig,ax=plt.subplots(2,2,figsize=(11.85,8.65))
    fig.subplots_adjust(top=.83,bottom=.167,left=.084,right=.98,hspace=.54,wspace=.42)
    fig.text(.024,.973,'The difference between DNA strands depends on the normal direction of development',
             fontsize=14.1,fontweight='bold',color=INK,va='top')
    fig.text(.024,.932,'Mouse cerebellum  •  Within each CpG, subtract the opposite strand’s modification from that of the strand favored by DNMT3A in vitro.',
             fontsize=9.9,color=SOFT,va='top')
    draw_assay(ax[0,0],d,'both','A','DNMT3A and TET favor the same strand')
    draw_assay(ax[0,1],d,'opposed','B','DNMT3A and TET favor opposite strands')
    draw_cells(ax[1,0],z)
    draw_odds(ax[1,1],m)
    lines=[
        'A and B show both mice per age. Gain and loss refer to changes ≥20 points in separate P12 and adult control pools. Exact 8-mers and other-mouse DNA levels are matched.',
        'C shows paired calls in the same P56–63 nucleus, averaged by source group. D compares discordant calls across source halves within exact 8-mers.',
        'Units are percentage points of modified CG, or log₂ odds ratios in D. Intervals omit chromosomes. A pair of calls can represent different DNA molecules.']
    for j,line in enumerate(lines):fig.text(.024,.084-j*.025,line,fontsize=8.25,color=SOFT,va='top')
    save(fig,FIG/'orientation')


if __name__=='__main__':figure()
