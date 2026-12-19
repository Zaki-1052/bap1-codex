# investigations/evoc_strands/figure.py
"""Display strand differences, the corresponding adult changes and sequence dependence."""
from common import *
from graphics import *
from matplotlib.ticker import MultipleLocator
from matplotlib.lines import Line2D

STUDY=Path(__file__).resolve().parent
TAB=STUDY/'results'
FIG=STUDY/'figures'
PAIRS=['M1','M2','F1','F2']
NAMES={'T':'Total modified CG','M':'5mCG','H':'5hmCG','EM':'Total, EM-seq'}
FAV='#00635a';OTHER='#9d5510'
SETS=['P12_ctrl','P12_mut','adult_ctrl','adult_mut']


def fmt(x):
    return f'{x:+.2f}'.replace('-','−')


def source():
    data=read(TAB/'rates.tsv.gz')
    a=data.query("group=='gain' and rule=='all1' and method in ['strong','aligned','opposed'] and side=='gap' "
            "and effect in @SETS and chemical in ['T','M','H']").copy()
    b=data.query("group=='gain' and rule=='joint1' and method=='strong' and effect=='adult' "
            "and side in ['favored','other','gap'] and chemical in ['T','M','H','EM','untyped']").copy()
    s=read(TAB/'rates_support.tsv.gz')
    for f in [a,b]:
        assert np.allclose(f[PAIRS].mean(1),f.value)
        for i,row in f.iterrows():
            q=s[(s.group==row.group)&(s.rule==row.rule)&(s.method==row.method)]
            assert len(q)==8 and q.fewest_after_omit.min()>100
            f.at[i,'min_n']=int(q.sites.min())
            f.at[i,'max_n']=int(q.sites.max())
    assert len(a)==36 and len(b)==15
    # Check the plotted changes independently against the screen-level table.
    obs=read(TAB/'rates_by_screen.tsv.gz')
    for row in pd.concat([a,b]).itertuples():
        k=obs[(obs.group==row.group)&(obs.rule==row.rule)&(obs.method==row.method)&
              (obs.chemical==row.chemical)&(obs.effect==row.effect)].copy()
        assert len(k)==8
        h=k.screen//10 if row.effect.startswith('P12') else k.screen%10
        k['pair']=k.sex+(3-h).astype(str)
        values=k.groupby('pair')[row.side].mean().loc[PAIRS].values
        np.testing.assert_allclose(values,[getattr(row,j) for j in PAIRS],atol=1.e-8,rtol=0)
    write(pd.concat([a,b]),TAB/'figure_chemistry.tsv')
    a=a.set_index(['method','chemical','effect'])
    b=b.set_index(['chemical','side'])
    for j in ['favored','other','gap']:
        np.testing.assert_allclose(b.loc['T',j].value,sum(b.loc[k,j].value for k in ['M','H','untyped']),atol=1.e-8)
    return a,b


def dot(ax,x,row,c,side=.075,interval=False):
    obs=row[PAIRS].to_numpy(float)
    for i,k in enumerate(obs):
        ax.scatter(x+np.linspace(-side,side,len(obs))[i],k,marker='o' if i<2 else 's',s=38,
                   color=c,zorder=5,edgecolor='white',linewidth=.7)
    ax.plot([x-1.45*side,x+1.45*side],[row.value,row.value],color=c,lw=2,zorder=3,solid_capstyle='butt')
    if interval:ax.plot([x,x],[row.pool_lo,row.pool_hi],color=c,lw=1.2,zorder=3)


def trajectory(ax,a,chemical,letter):
    panel(ax,letter,NAMES[chemical])
    reference(ax);zero(ax)
    for key,c,shift in [('ctrl',WT,-.134),('mut',KO,.134)]:
        values=[]
        for j,age in enumerate(['P12','adult']):
            row=a.loc['strong',chemical,age+'_'+key]
            mid=j+shift
            dot(ax,mid,row,c)
            values.append(row.value)
            ax.text(mid,row[PAIRS].min()-.31 if key=='mut' else row[PAIRS].max()+.38,fmt(row.value),color=c,ha='center',va='top' if key=='mut' else 'bottom',fontsize=9.6,fontweight='bold')
        ax.plot([shift,1+shift],values,color=c,lw=1.4,zorder=2,alpha=.8)
    ax.set(xlim=(-.51,1.51),ylim=(-2.75,9.95),yticks=[-2,0,2,4,6,8],
           xticks=[0,1],xticklabels=['P12','Adult'])
    if chemical=='T':ax.set_ylabel('Favored − other strand (points)')


def genotype(ax,b):
    panel(ax,'D','Most of the adult decrease is on one strand')
    reference(ax);zero(ax)
    for j,k in enumerate(['T','EM','M','H']):
        for name,off,c in [('favored',-.16,FAV),('other',.16,OTHER)]:
            x=j+off
            row=b.loc[k,name]
            dot(ax,x,row,c,side=.088,interval=True)
            above=row.value>.45
            ax.text(x,row.pool_hi+.11 if above else row.pool_lo-.17,fmt(row.value),ha='center',va='bottom' if above else 'top',fontsize=9.1,fontweight='bold',color=c)
    ax.set(xlim=(-.53,3.53),ylim=(-4.45,2.35),yticks=range(-4,3),
           ylabel='Adult mutant − control (points)',xticks=range(4),
           xticklabels=['Total\nevoC','Total\nEM-seq','5mCG\nevoC','5hmCG\nevoC'])
    points_legend(ax,[('Favored',FAV),('Other',OTHER)],'upper left',columns=2)


def contexts(ax,a):
    panel(ax,'E','The sign of the 5mCG gap depends on sequence')
    reference(ax);zero(ax)
    for j,label in enumerate(['aligned','strong','opposed']):
        for k,c,off in [('ctrl',WT,-.154),('mut',KO,.154)]:
            row=a.loc[label,'M','adult_'+k]
            x=j+off
            dot(ax,x,row,c,side=.089)
            h=row[PAIRS].max()+.45 if row.value>0 else row[PAIRS].min()-.43
            ax.text(x,h,fmt(row.value),ha='center',va='bottom' if row.value>0 else 'top',color=c,fontsize=9.4,fontweight='bold')
    sizes=[int(a.loc[(k,'M','adult_ctrl'),'min_n']) for k in ['aligned','strong','opposed']]
    labs=[f'{label}\n≥{n:,} CpGs' for n,label in zip(sizes,['Same side','Strong preference','Opposite sides'])]
    ax.set(xticks=range(3),xticklabels=labs,xlim=(-.49,2.49),ylim=(-6.5,10),yticks=[-6,-4,-2,0,2,4,6,8],
           ylabel='Adult 5mCG gap (points)')


def make():
    a,b=source()
    figure=plt.figure(figsize=(12.6,8.5))
    top=figure.add_gridspec(1,3,left=.084,right=.985,bottom=.569,top=.858,wspace=.21)
    base=figure.add_gridspec(1,2,left=.084,right=.985,bottom=.19,top=.458,wspace=.24)
    figure.text(.03,.961,'Bap1 mutants develop a smaller difference between the two strands of a CpG',
                fontweight='bold',fontsize=16.8,color=INK)
    figure.text(.03,.920,'Cerebellar evoC at sites of normal CG gain     •     Four pools per genotype and age     •     18,464–19,440 strongly oriented CpGs per selection',
                color=SOFT,fontsize=10.5)
    for k,l,j in zip(['T','M','H'],'ABC',range(3)):trajectory(figure.add_subplot(top[0,j]),a,k,l)
    genotype(figure.add_subplot(base[0,0]),b)
    contexts(figure.add_subplot(base[0,1]),a)
    handles=[Line2D([0],[0],color=c,marker='o',lw=1.6,ms=5,label=label) for c,label in [(WT,'Control'),(KO,'Bap1 mutant')]]
    figure.axes[1].legend(handles=handles,ncol=1,loc='upper left',borderaxespad=.55,fontsize=9.2)
    figure.text(.03,.102,'The favored side has the higher DNMT3A score. Strong preference requires a difference of ≥2 SD. Circles show male pools and squares female pools.',color=SOFT,fontsize=9)
    figure.text(.03,.076,'A–C use the same CpGs across ages in different mice. D shows four matched changes and 95% t intervals on ≥18,355 sites also covered by EM-seq.',color=SOFT,fontsize=9)
    figure.text(.03,.05,'In E, same and opposite compare which strand the DNMT3A and TET scores favor (differences ≥1 and ≥0.5 SD). Both groups can overlap the strong set.',color=SOFT,fontsize=9)
    figure.text(.03,.024,'All differences are percentage points. Both genomic strands were measured in every relevant pool. The assay does not link the two strands of an original duplex.',color=SOFT,fontsize=9)
    save(figure,FIG/'chemistry')


if __name__=='__main__':make()
