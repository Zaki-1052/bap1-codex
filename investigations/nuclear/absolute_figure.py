# investigations/nuclear/absolute_figure.py
"""Show mean 5mCG and 5hmCG as well as their sum, preserving each observed DNA pool."""
from common import *
from graphics import *
DIR=Path(__file__).resolve().parent

def main():
    d=read(DIR/'results/lineage_timing_libraries.tsv.gz')
    a=d.query("regime=='ctrl8_0.15' and score=='timing' and stratified_by=='ctrl8' and method=='mean'")
    b=read(DIR/'results/timing_absolute.tsv')
    b=b.query("panel=='lineage'")
    fig,axes=plt.subplots(2,3,figsize=(12.1,7.3),gridspec_kw={'wspace':.26,'hspace':.61})
    for j,(m,top) in enumerate([('sum',56),('mc',45),('hmc',23)]):
        for i,(field,group) in enumerate([('avg_low','earlier'),('avg_high','later')]):
            ax=axes[i,j]
            u=a[a.mark=='core_'+m]
            info=b[(b.history==group)&(b.metric=='core_'+m)]
            if m=='sum':title='5mCG + 5hmCG'
            else:title=LABEL[m]
            panel(ax,'ABCDEF'[3*i+j],title)
            ax.set_ylim(0,top)
            for order,gt in enumerate(['control','mutant']):
                color=COLORS[gt]
                means=[]
                for z,age in enumerate(['P12','adult']):
                    record=u[(u.stage==age)&(u.condition==gt)]
                    val=record[field].values
                    assert len(val)==4
                    x=z+.095*(order*2-1)
                    means.append(val.mean())
                    groups_with_mean(ax,x,val,color,jit=.076,size=26)
                # Common endpoints represent different cohorts, not repeated sampling.
                ax.plot(np.array([0.,1.])+.095*(order*2-1),means,color=color,lw=1.4,alpha=.75,zorder=2)
                target=info.loc[info.contrast.eq(gt+'_dev'),'delta'].item()
                assert abs(means[1]-means[0]-target)<1.e-5
            ax.set_xticks([0,1],['P12','Adult'])
            ax.set_xlim(-.24,1.24)
            if j==0:ax.set_ylabel('Modified CG in ±200 bp (%)')
            reference(ax)
            effect=info.query("contrast=='adult_minus_P12'").iloc[0]
            ax.text(.5,-.20,f'Interaction {effect.delta:+.2f}  [{effect.lo:+.2f}, {effect.hi:+.2f}]',color=SOFT,
                         transform=ax.transAxes,ha='center',fontsize=9.2)
    fig.text(.127,.943,'Earlier-active sites   ·   7,280',weight='bold',color='#885610',size=12)
    fig.text(.127,.466,'Later-active sites   ·   7,290',weight='bold',color='#116878',size=12)
    key=[Line2D([0],[0],color=c,marker='o',ms=5,lw=1.4,label=l) for c,l in [(WT,'Control'),(KO,'Mutant')]]
    fig.legend(handles=key,bbox_to_anchor=(.903,.98),loc='upper right',ncols=2)
    fig.text(.127,.007,'Each dot is one pool of three mice. Lines join genotype means for separate age groups. All panels use the same loci and common measured CpGs.',fontsize=9,color=SOFT)
    fig.text(.127,-.016,'Interaction is the mutant minus control difference in the developmental change, in percentage points, with a model-based 95% interval.',fontsize=9,color=SOFT)
    save(fig,DIR/'figures/core_trajectories')
if __name__=='__main__':main()
