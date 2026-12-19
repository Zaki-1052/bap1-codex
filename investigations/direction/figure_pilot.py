# investigations/direction/figure_pilot.py
"""Show mice and uneven coverage beside the computational sensitivity tests."""
from common import *
from graphics import *

HOME=Path(__file__).resolve().parent
TAB=HOME/'results'
COLORS=[WT,KO,WT,KO]
MICE=['ctrl_3139','mut_3391','ctrl_3200','mut_3201']
TARGET='mutant_minus_control'
GROUPS=['all','stable','gain','loss']


def sources():
    m=read(TAB/'pilot_mice.tsv.gz')
    v=m.query("mode=='both_strands' and group=='gain' and metric=='A' and response=='pilot'")
    u=v.groupby('sample').agg(n=('n','min'),max_n=('n','max'),value=('value','mean'),
            minimum=('value','min'),maximum=('value','max'),screens=('value','size')).loc[MICE]
    assert len(v)==8 and (u.screens==2).all()
    write(u.reset_index(),TAB/'figure_pilot_samples.tsv')
    v=read(TAB/'pilot_effects.tsv.gz')
    a=v[(v.result==TARGET)&v.response.eq('pilot')&v.metric.isin(['A','shift_A'])&v.group.isin(GROUPS)]
    a=a[a['mode'].isin(['both_strands','single_adjusted','one_each','paired_normal','has_common_pair'])]
    np.testing.assert_allclose(u.value.values[1::2]-u.value.values[::2],
        a.query("mode=='both_strands' and metric=='A' and group=='gain'")[['pair1','pair2']].to_numpy()[0],atol=1e-8)
    b=read(TAB/'pilot_shared_effects.tsv.gz')
    b=b.query("group=='gain' and feature=='A' and coverage=='pilot' and response in ['pilot','naive'] and "
            "mode in ['same_observed','transfer_age7_difference','transfer_age79_difference']").copy()
    b['metric']=b['feature']
    a=pd.concat([a,b],ignore_index=True)
    write(a,TAB/'figure_pilot_sources.tsv')
    return u,a


def libraries(ax,t):
    panel(ax,'A','Normal gains, both strands observed')
    loc=[0,.58,1.56,2.14]
    vals=t.value.to_numpy()
    ax.plot(loc[:2],vals[:2],color='#bac6d0',lw=1.4)
    ax.plot(loc[2:],vals[2:],color='#bac6d0',lw=1.4)
    for j,(k,r) in enumerate(t.iterrows()):
        ax.vlines(loc[j],r.minimum,r.maximum,color=COLORS[j],lw=1.35)
        ax.scatter(loc[j],r.value,s=55,color=COLORS[j],ec='white',lw=.6,zorder=4)
        ax.text(loc[j]+.017,r.maximum+.22,f'{r.value:.2f}',ha='center',va='bottom',fontweight='bold',color=COLORS[j])
    ax.set(xticks=loc,xticklabels=[f'{k[-4:]}\n{t.at[k,"n"]:,}' for k in MICE],xlim=(-.42,2.55),ylim=(0,5.55),
           ylabel='Strand slope (points per score SD)',xlabel='Mouse ID and minimum paired CpGs')
    reference(ax)
    points_legend(ax,[('Control',WT),('Bap1 mutant',KO)],columns=2,loc='upper center')


def point_effect(ax,h,y,color):
    ax.hlines(y,h.lo,h.hi,color=color,lw=1.2,zorder=2)
    ax.scatter(h.value,y,color=color,s=32,edgecolor='white',lw=.45,zorder=4)


def regional(ax,d):
    panel(ax,'B','Genotype difference by normal trajectory')
    sub=d[(d.response=='pilot')&(d.metric=='A')].set_index(['mode','group'])
    for j,g in enumerate(GROUPS):
        for mode,step,color in [('both_strands',-.125,INK),('single_adjusted',.125,HMC)]:
            h=sub.loc[mode,g]
            point_effect(ax,h,j+step,color)
    ax.axvline(0,ymax=.80,color=SOFT,lw=.8,ls=(0,(3,3)))
    ax.set(yticks=np.arange(4),yticklabels=['All','Stable','Gain','Loss'],xlabel='Mutant − control slope (points per SD)',
           ylim=(3.5,-1.26),xlim=(-6,1.57))
    points_legend(ax,[('Both strands',INK),('Includes single strands',HMC)],columns=2,fontsize=8.6,loc='upper center')


def transfer(ax,d):
    panel(ax,'C','Do coverage differences explain the result?')
    cols=[('same_observed','pilot','Opposite batch',INK),('same_observed','naive','No subtraction',INK),
          ('transfer_age7_difference','pilot','7-week control',SOFT),('transfer_age79_difference','pilot','79-week control',SOFT)]
    for j,(mode,r,label,c) in enumerate(cols):
        h=d[(d['mode']==mode)&(d.response==r)].iloc[0]
        point_effect(ax,h,j,c)
        ax.text(h.hi+.10,j,f'{h.value:+.2f}'.replace('-','−'),ha='left',va='center',color=c,fontweight='bold',fontsize=9.)
    ax.axhline(1.5,color=GRID,lw=.8)
    ax.axvline(0,color=SOFT,lw=.8,ls=(0,(3,3)))
    ax.set(ylim=(3.58,-.55),yticks=np.arange(4),yticklabels=[k[2] for k in cols],
            xlabel='Difference in strand slope (points per SD)',xlim=(-3.04,1.1))


def checks(ax,d):
    panel(ax,'D','Normal gains, sequence shifted by 21 bp')
    a=d[(d.group=='gain')&d.response.eq('pilot')].set_index(['mode','metric'])
    labels=['Both strands','One call per side','Shared with He','Add single strands']
    for j,tag in enumerate(['both_strands','one_each','paired_normal','single_adjusted']):
        for metric,color,dy in [('A',INK,-.13),('shift_A','#a4aaaf',.13)]:
            point_effect(ax,a.loc[tag,metric],j+dy,color)
    ax.axvline(0,color=SOFT,lw=.8,ls=(0,(3,3)))
    points_legend(ax,[('At CpG',INK),('Shifted score','#a4aaaf')],columns=2,fontsize=8.8,loc='upper center')
    ax.set(yticks=np.arange(4),yticklabels=labels,xlim=(-3.45,1.),ylim=(3.55,-1.29),
            xlabel='Mutant − control slope (points per SD)')


def main():
    m,t=sources()
    fig,axes=plt.subplots(2,2,figsize=(12.3,8.45))
    fig.subplots_adjust(left=.131,right=.98,bottom=.175,top=.828,wspace=.50,hspace=.57)
    fig.text(.024,.972,'Bap1 mutants show weaker alignment with DNMT3A sequence preference in pilot WGBS',
            fontsize=14.1,fontweight='bold',va='top')
    fig.text(.024,.931,'Adult cerebellum  •  WGBS  •  Two males per genotype  •  The slope relates differences in modified CG to the difference in strand scores at the same CpG.',
            fontsize=9.6,color=SOFT,va='top')
    libraries(axes[0,0],m);regional(axes[0,1],t);transfer(axes[1,0],t);checks(axes[1,1],t)
    lines=['A shows each mouse averaged over two separate P12 screens, with the range. Intervals in B–D omit chromosomes and hold the four mice fixed.',
           'C starts with sites measured on the same strand, with or without subtracting the other batch’s effect. The last two rows apply pilot coverage to normal mice.',
           'D compares the sequence at the measured CpG with a shifted control. He sites require both strands in all four external WGBS libraries. No duplex pairing is implied.']
    for j,line in enumerate(lines):fig.text(.024,.086-j*.0245,line,fontsize=8.45,color=SOFT,va='top')
    save(fig,HOME/'figures/pilot')


if __name__=='__main__':main()
