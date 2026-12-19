# investigations/state_mixture/code/counterfigure.py
"""Illustrate the direction test using two chromatin-defined exceptions."""
from common import *
from graphics import INK,SOFT,GRID,WT,KO,HMC,MC,panel
from figures import save_figure,dot,grid
from effects import stat
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def main():
    fig=plt.figure(figsize=(14.6,5.2))
    gridset=fig.add_gridspec(1,3,left=.065,right=.98,bottom=.225,top=.662,
                          width_ratios=[1.28,.82,1.05],wspace=.68)
    a,b,c=[fig.add_subplot(q) for q in gridset]
    fig.suptitle('A simple shift toward younger granule profiles predicts the wrong ATAC direction',
                 x=.02,y=.992,ha='left',fontsize=15.6,fontweight='bold')
    fig.text(.02,.885,'Numerator',color=MC,fontweight='bold',fontsize=10)
    fig.text(.124,.885,'69 elements at sites of normal CG modification loss with higher H3K4me3 and RING1B in mutants.',fontsize=10)
    fig.text(.02,.829,'Denominator',color=HMC,fontweight='bold',fontsize=10)
    fig.text(.124,.829,'1,769 elements at sites of normal CG modification gain with lower H3K27ac in mutants.',fontsize=10)
    refs=readtab(OUT/'opposite_profiles.tsv.gz').query(
        "mode=='main' and not disjoint and not distal and split==11 and ref in ['F','M']")
    rows=['P04pro','P07pro','P04diff','P07diff','P14diff','P04mat','P07mat','P14mat']
    pos=np.array([0.,1.,2.6,3.6,4.6,6.2,7.2,8.2])
    data=[]
    for col,key,dx in [(MC,'a_vs_adult',-.12),(HMC,'b_vs_adult',.12)]:
        for ref,marker,dd in [('F','o',-.10),('M','s',.10)]:
            sel=refs[refs.ref==ref].set_index('state').loc[rows]
            y=sel[key].to_numpy()
            assert (y<1).all() if dx<0 else (y>1).all()
            data.append(sel.reset_index()[['state','ref','a','b',key]].rename(columns={key:'relative'}).assign(series=key))
            a.scatter(pos+dx+dd,y,marker=marker,s=26,fc=col,ec='white',lw=.4,zorder=4)
    a.axhline(1.,ls='--',lw=1.,color=SOFT)
    a.text(.12,1.01,'P63',transform=a.get_yaxis_transform(),va='bottom',color=SOFT,fontsize=8.2)
    a.set_ylim(0.,1.95)
    a.set_yticks([0,.5,1,1.5])
    a.set_ylabel('Normal accessibility relative to P63')
    a.set_xlim(-.7,8.9)
    a.set_xticks(pos,['P4','P7','P4','P7','P14','P4','P7','P14'])
    for where,name in [(.5,'Progenitor'),(3.6,'Differentiating'),(7.2,'Mature')]:
        a.text(where,-.177,name,transform=a.get_xaxis_transform(),ha='center',va='center',fontsize=8.8)
    a.set_axisbelow(True)
    a.grid(axis='y',color=GRID,lw=.6)
    panel(a,'A','Each earlier state lowers the ratio')
    a.legend(handles=[Line2D([0],[0],ls='none',c=SOFT,marker=sym,ms=5,label=label)
               for sym,label in [('o','Female reference'),('s','Male reference')]],ncols=2,
               loc='upper center',bbox_to_anchor=(.50,-.225),handletextpad=.25,fontsize=8.4)
    write(pd.concat(data,ignore_index=True),'figure_opposite_normal.tsv')
    bulk=readtab(OUT/'opposite_libraries.tsv').query(
         "mode=='main' and assay=='end' and not disjoint and not distal and split==11")
    v=bulk[NAMES].to_numpy(float)[0]
    check=stat(v)
    for j,month in enumerate(['March','July']):
        center=j*2.
        for k,col in enumerate([WT,KO]):
            line=v[(BATCH==j)&(BULK==k)]
            x=center+(k-.5)*.65
            b.hlines(line.mean(),x-.25,x+.25,lw=1.6,color=col)
            b.scatter(x+np.linspace(-.16,.16,3),line,fc=col,ec='white',lw=.5,s=36,zorder=3)
        b.text(center,2.135,f"+{check[month.lower()]:.2f}",ha='center',color=INK,fontweight='bold',fontsize=9.5)
    b.set_xticks([0.,2.],['March','July'])
    b.set_ylim(.67,2.25)
    b.set_xlim(-.85,2.85)
    b.set_ylabel('ATAC log₂ ratio in each library')
    b.axvline(1.,c=GRID,lw=.8)
    b.set_axisbelow(True)
    b.grid(axis='y',color=GRID,lw=.6)
    panel(b,'B','Adult mutants have higher ratios')
    b.legend(handles=[Line2D([0],[0],ls='none',c=color,marker='o',ms=5,label=label)
               for color,label in [(WT,'Control'),(KO,'Mutant')]],ncols=2,
               loc='upper center',bbox_to_anchor=(.50,-.17),handletextpad=.25,fontsize=8.5)
    write(bulk,'figure_opposite_libraries.tsv')
    tests=readtab(OUT/'opposite.tsv').query("mode=='main' and assay=='end'")
    entries=[]
    for split,distal,disjoint,label in [(11,False,False,'Atlas match'),(11,True,False,'Distal'),
                                  (22,False,False,'Other DNA half'),(11,False,True,'Exclusive labels')]:
        u=tests[tests.split.eq(split)&tests.distal.eq(distal)&tests.disjoint.eq(disjoint)]
        assert len(u)==1
        entries.append(u.assign(label=label))
    origin=readtab(OUT/'opposite_source.tsv').query(
          "split==11 and not distal and not disjoint and region=='tiles' and assay=='end'")
    entries.append(origin.assign(label='All source tiles'))
    z=pd.concat(entries,ignore_index=True)
    np.testing.assert_allclose(z.effect.iloc[0],check['effect'],atol=1.e-9)
    for j,row in enumerate(z.itertuples()):
        dot(c,4-j,row.effect,row.lo,row.hi,INK)
        c.text(1.24,4-j,f'{row.effect:+.2f}',ha='right',va='center',fontsize=8.8)
    grid(c,[4,3,2,1,0],z.label.to_list(),(-.05,1.26),[0,.25,.5,.75,1.])
    c.set_ylim(-.45,4.45)
    c.set_xlabel('Mutant − control log₂ ratio')
    panel(c,'C','The sign persists across definitions')
    write(z,'figure_opposite_sensitivity.tsv')
    fig.text(.415,.03,'Exploratory comparison. Lines in C give 95% library intervals. ATAC signal cannot establish cell counts.',
             ha='left',color=SOFT,fontsize=8.8)
    save_figure(fig,'opposite')


if __name__=='__main__':
    main()
