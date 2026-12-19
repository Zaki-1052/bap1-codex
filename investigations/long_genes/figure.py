# investigations/long_genes/figure.py
"""Long genes, comparing intronic and splice signal under common definitions."""
import matplotlib.pyplot as plt
import numpy as np
from introns import TAB,read,write,bam_list,pd

FIG=TAB.parent/'figures'
BLUE='#22537D'; OCHRE='#B64D27'; TEAL='#007D78'; INK='#1A3444'; FAINT='#D6DFE6'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,
                     'axes.labelcolor':INK,'text.color':INK,'xtick.color':INK,'ytick.color':INK,
                     'axes.edgecolor':FAINT,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.spines.left':False,'xtick.major.size':3,'ytick.major.size':0})


def section(ax,title,subtitle):
    ax.text(0,1.18,title,weight='bold',transform=ax.transAxes,fontsize=12.0,va='bottom')
    ax.text(0,1.055,subtitle,transform=ax.transAxes,fontsize=9.5,va='bottom')
    ax.axvline(0,ls='--',lw=1,color='#91A3B0',zorder=1)
    ax.grid(axis='x',lw=.65,color='#EBF0F3')
    ax.set_axisbelow(True)


def mark(a,r,y,color,shift=0):
    v=r['value']
    a.plot([r.lo,r.hi],[y+shift]*2,color=color,lw=2,zorder=3)
    a.plot(v,y+shift,'o',ms=6.5,color=color,mec='white',mew=.7,zorder=4)


def main():
    f,axes=plt.subplots(2,2,figsize=(12.4,8.55))
    f.subplots_adjust(left=.162,right=.966,bottom=.165,top=.792,wspace=.555,hspace=.88)
    f.text(.043,.953,'Long genes in adult Bap1 mutant cerebellum',weight='bold',fontsize=18)
    f.text(.043,.912,'Nuclear RNA differences across each gene and their relationship to gene-body DNA modification',fontsize=12)
    gr=read(TAB/'gradient_effects.tsv.gz')
    gr=gr[(gr.ends=='main')&(gr.minimum==10)&(gr.variant=='intron_pairs_sense')&(gr.pseudocount==.5)]
    g=gr.rename(columns={'estimate':'value'})
    p=axes[0,0]
    section(p,'A   Amount and position of intronic RNA','Mutant minus control, 7 libraries each')
    styles=[('total','All intronic',BLUE,.13),('ratio','Distal / proximal',OCHRE,-.13)]
    groups=['all_long','Brd','Etv']
    selected=g[g.panel.isin(groups)&g.metric.isin(['total','ratio'])].copy()
    assert len(selected)==6
    write(selected,TAB/'plotted_gradient.tsv')
    for y,key in enumerate(groups[::-1]):
        for metric,lab,color,j in styles:
            row=selected[(selected.panel==key)&(selected.metric==metric)].iloc[0]
            mark(p,row,y,color,j)
    p.set(yticks=[0,1,2],yticklabels=['Etv1 list (29)','Brd4 list (61)','All (1,508)'],ylim=(-.5,2.78),
          xlim=(-.93,.39),xlabel='Genotype effect (log₂)')
    for _,lab,color,j in styles:p.plot([],[],'o-',color=color,label=lab)
    p.legend(loc='upper left',frameon=False,ncols=2,fontsize=9,handletextpad=.5,columnspacing=1.4,borderpad=.15)
    p=axes[0,1]
    section(p,'B   RNA association with 5hmCG share','Intron minus splice-junction correlation')
    e=read(TAB/'component_effects.tsv.gz')
    e=e[(e.specification=='main')&(e.read_cut==10)&(e.measure=='intron_minus_junction')&
        e.outcome.eq('share')&e.control.isin(['none','normal'])&e.method.isin(['rank','pearson','scaled_covariance'])]
    assert len(e)==6
    write(e,TAB/'plotted_correlations.tsv')
    for y,k in enumerate(['scaled_covariance','pearson','rank']):
        for key,col,off in [('none',BLUE,.13),('normal',TEAL,-.13)]:
            mark(p,e[(e.control==key)&(e.method==k)].iloc[0],y,col,off)
    p.set(yticks=[0,1,2],yticklabels=['Reliability¹','Pearson','Spearman'],ylim=(-.5,2.78),xlim=(-.053,.217),
         xlabel='Difference in correlation')
    for lab,col in [('Raw (1,219)',BLUE),('Adjusted (1,218)',TEAL)]:p.plot([],[],'o-',color=col,label=lab)
    p.legend(loc='upper left',frameon=True,facecolor='white',framealpha=1,edgecolor='white',
             ncols=2,fontsize=9,handletextpad=.5,columnspacing=1.4,borderpad=.15)
    eff=read(TAB/'relative_effects.tsv.gz')
    fit=eff[(eff.kind=='main')&(eff.cut==10)&eff.target.eq('share')&eff.metric.eq('intron_minus_junction')].set_index('control')
    p=axes[1,0]
    section(p,'C   Relative RNA signal by sample','Slope for log₂(intron / splice) in each RNA library')
    labs=read(TAB/'relative_libraries.tsv.gz')
    ar=labs[(labs.kind=='main')&(labs.cut==10)&labs.target.eq('share')&
        labs.metric.eq('intron_minus_junction')&labs.control.eq('none')].set_index('sample')
    m=bam_list()
    data=m[['public_name','age_days','sex','condition']].copy()
    data['score']=ar.loc[m.public_name].score.values
    data['pair']=m.public_name.str[-1].astype(int)
    write(data,TAB/'plotted_libraries.tsv')
    labels=[];diff=[]
    for j,u in data.groupby('pair'):
        a,b=u.score.to_numpy()
        assert list(u.condition)==['ctrl','mut']
        p.plot([a,b],[7-j]*2,color='#A2B5C4',lw=1.6,zorder=1)
        for x,c in [(a,BLUE),(b,OCHRE)]:p.plot(x,7-j,'o',ms=6,color=c,mec='white',mew=.55,zorder=2)
        labels.append(f'{j}    P{u.age_days.iloc[0]}   '+u.sex.iloc[0][0].upper())
        diff.append(b-a)
    assert np.isclose(np.mean(diff),fit.loc['none','delta'])
    p.set(yticks=np.arange(7),yticklabels=labels[::-1],ylim=(-.6,7.5),xlabel='Log₂ ratio per SD of DNA share change')
    for lab,col in [('Control',BLUE),('Mutant',OCHRE)]:p.plot([],[],'o',color=col,label=lab)
    p.legend(loc='upper left',frameon=False,ncols=2,fontsize=9,borderpad=0,handletextpad=.25)
    p=axes[1,1]
    section(p,'D   Effect on the relative RNA slope','Mutant minus control, 95% RNA library intervals')
    f1=eff[(eff.target=='share')&(eff.cut==10)&eff.metric.eq('intron_minus_junction')&
          (((eff.kind=='main')&eff.control.isin(['none','external','abundance','B1_hold','B2_hold']))|
            ((eff.kind=='common_splice')&eff.control.eq('abundance')))].rename(columns={'delta':'value'})
    assert len(f1)==6
    write(f1,TAB/'plotted_slopes.tsv')
    for j,(_,row) in enumerate(f1.iterrows()):mark(p,row,5-j,BLUE if j==0 else TEAL)
    p.set(yticks=range(6),yticklabels=['Shared splice²','DNA batch 2','DNA batch 1','+ RNA levels','Normal profiles','Unadjusted'],
          ylim=(-.6,5.6),xlabel='Slope difference (log₂ ratio per residual SD)',xlim=(-.021,.101))
    for v in axes.ravel():v.tick_params(axis='y',pad=7)
    f.text(.043,.075,'A uses genes with intron coverage near both ends. B–D exclude external long-transcript lists. The share is 5hmCG / (5mCG + 5hmCG).',fontsize=9.4)
    f.text(.043,.048,'¹ B uses 95% chromosome intervals and the last row adjusts for repeatability. A and D give 95% library intervals for the chosen genes.',fontsize=9.4)
    f.text(.043,.021,'² Junctions present in every annotated isoform (333 genes). C shows age- and sex-matched comparisons, without assuming litter pairs.',fontsize=9.4)
    FIG.mkdir(exist_ok=True)
    for ext in ['pdf','png']:f.savefig(FIG/('relative.'+ext),dpi=230)
    print('checked',len(data),'libraries',np.mean(diff),len(f1),'direct slope estimates')


if __name__=='__main__':main()
