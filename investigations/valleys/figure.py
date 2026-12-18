# investigations/valleys/figure.py
"""Developmental levels, adjusted differences and independent cortical sensitivities at transient regions."""
from common import *
from graphics import *

HOME=R/'investigations/valleys'
TAB=HOME/'results'
FIG=HOME/'figures'
LEVELS=['R_gain','R_below']
MARK=['RING1B gain','Below cutoff']
CL=['#904278','#37618c']


def age_panel(ax,z,group):
    for j,(name,color) in enumerate([('ctrl',WT),('mut',KO)]):
        keys=['core_total_P12_'+name,'core_total_adult_'+name]
        t=z[z.group.eq(group)].set_index('measure').loc[keys]
        Y=t.value.to_numpy()
        X=np.array([0,1])+.036*(2*j-1)
        ax.plot(X,Y,lw=2,c=color,zorder=2)
        ax.vlines(X,t.lo,t.hi,color=color,lw=1.5)
        ax.scatter(X,Y,fc=color,ec='white',linewidth=.7,s=55,zorder=4)
        for i,(x,y) in enumerate(zip(X,Y)):
            shift_x=-.075 if i==0 else .065
            if i==0:shift_y=-3.4 if j==0 else 3.6
            else:shift_y=2.7 if j==0 else -2.7
            ax.text(x+shift_x,y+shift_y,f'{y:.1f}',ha='right' if i==0 else 'left',va='center',color=color,weight='bold')
    ax.set(xlim=(-.41,1.43),ylim=(0,48),ylabel='Total modified CG (%)')
    ax.set_xticks([0,1],['P12','Adult'])
    reference(ax)
    points_legend(ax,[('Control',WT),('Bap1 mutant',KO)],loc='upper left',columns=1)
    panel(ax,'A' if group=='R_gain' else 'B',MARK[LEVELS.index(group)]+('   ·   143–145 sites' if group=='R_gain' else '   ·   533–557 sites'))


def forest(ax,t):
    panels=['observed','DNA','DNA_state','DNA_Ub','all_changes']
    labels=['Observed','Control DNA','Add chromatin','Add H2AK119ub','Add other changes']
    y=t.set_index('model').loc[panels]
    for j,m in enumerate(y.itertuples()):
        color=CL[0] if m.Index=='DNA_Ub' else INK
        ax.plot([m.lo,m.hi],[-j,-j],color=color,lw=1.5)
        ax.scatter(m.delta,-j,color=color,edgecolor='white',s=42,lw=.55,zorder=3)
        ax.text(.50,-j,f'{m.delta:.1f}'.replace('-','−'),va='center',color=color)
    ax.axvline(0,lw=.8,ls='--',color=SOFT)
    ax.set_axisbelow(True)
    ax.grid(axis='x',color=GRID,lw=.6)
    ax.set_yticks(-np.arange(len(y)),labels)
    ax.set_xticks([-12,-9,-6,-3,0])
    ax.tick_params(axis='y',length=0)
    ax.spines['left'].set_visible(False)
    ax.set(xlim=(-14,3.2),ylim=(-4.6,.56))
    ax.set_xlabel('Difference in adult Bap1 effect (points)\nRING1B gain minus below cutoff')
    panel(ax,'C','After matching the sites')


def genotypes(ax,w):
    keys=['lab_effect','Li_delta','Gu_a1','Gu_dN','Gu_a2']
    ticks=['Bap1','Dnmt3a','3a1','3a1 ΔN','3a2']
    for j,k in enumerate(LEVELS):
        t=w[w.group.eq(k)].set_index('measure').loc[keys]
        x=np.arange(len(t))+.105*(2*j-1)
        ax.vlines(x,t.lo,t.hi,color=CL[j],lw=1.5)
        ax.scatter(x,t.value,fc=CL[j],ec='white',linewidth=.7,s=45,zorder=3)
    for a,m in zip([0,1,3],['Lab','Li','Gu et al.']):
        ax.text(a,5.2,m,ha='center',color=SOFT,fontsize=9)
    ax.axvline(.50,color=GRID,lw=.8)
    ax.axvline(1.5,color=GRID,lw=.8)
    ax.set_xlim(-.60,4.62);ax.set_ylim(-44,9)
    ax.set_xticks(np.arange(len(ticks)),ticks)
    ax.set_yticks([-30,-20,-10,0])
    ax.set_ylabel('Mutant − control (points)')
    zero(ax);reference(ax)
    points_legend(ax,list(zip(MARK,CL)),loc='lower left',columns=2)
    panel(ax,'D','Sensitivity at the same CpGs')


def main():
    z=read(TAB/'fate.tsv.gz').query("panel=='ring' and group in @LEVELS and cut==30 and "
               "category=='absolute' and state=='early_only' and measure in ['core_total_P12_ctrl','core_total_P12_mut','core_total_adult_ctrl','core_total_adult_mut']")
    c=read(TAB/'conditional.tsv.gz').query("panel=='ring' and subset=='early_only' and cut==30 and measure=='core_total_adult'")
    w=read(TAB/'external_P39Gu.tsv.gz').query("panel=='ring' and group in @LEVELS and state=='early_only' and "
               "category=='group' and window=='core' and measure in ['lab_effect','Li_delta','Gu_a1','Gu_dN','Gu_a2']")
    assert len(z)==8 and len(w)==10 and len(c)==8
    write(pd.concat([z.assign(figure='A-B'),c.assign(figure='C'),w.assign(figure='D')],ignore_index=True),
          TAB/'panel_data.tsv',float_format='%.10g')
    fig=plt.figure(figsize=(11.7,8.95))
    gs=fig.add_gridspec(2,2,left=.13,right=.97,bottom=.262,top=.85,hspace=.52,wspace=.44)
    a,b,cx,d=[fig.add_subplot(gs[i,j]) for i in range(2) for j in range(2)]
    age_panel(a,z,'R_gain')
    age_panel(b,z,'R_below')
    forest(cx,c)
    genotypes(d,w)
    fig.text(.019,.964,'RING1B gains mark sites where Bap1 mutants acquire less DNA modification',fontsize=14.2,weight='bold')
    fig.text(.019,.922,'In controls, these sites fall within low-modification regions at P12 and outside them in adults   /   401 bp windows',color=SOFT)
    fig.text(.019,.155,'A–C   Each split tests two pools per age and genotype. Separate controls define the sites, so counts vary by split.',fontsize=9)
    fig.text(.019,.128,'C   The matched groups have similar normal gains. Their gap in adult modification depends on how closely their other properties match.',fontsize=9)
    fig.text(.019,.101,'D   On 126–127 RING1B gains and 450–469 comparison sites, compare adult cerebellar Bap1 loss with separate cortical perturbations.',fontsize=9)
    fig.text(.019,.074,'Li, P39 excitatory neurons. Gu, P21 neuronal nuclei. Two libraries per cortical group. ΔN denotes loss of the DNMT3A1 N-terminal region.',fontsize=9)
    fig.text(.019,.047,'All intervals show variation across chromosome omissions. Below cutoff denotes RING1B peaks without a significant change at FDR 0.05.',fontsize=9)
    save(fig,FIG/'acquisition')


if __name__=='__main__':main()
