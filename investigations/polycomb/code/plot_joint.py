# investigations/polycomb/code/plot_joint.py
"""Joint adult H3K27me3 response and its recurrence in the reserved chromosomes."""
from helpers import *
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import PercentFormatter
from matplotlib.lines import Line2D

INK='#17293b';QUIET='#46586c';AUB='#86345f';BLUE='#1b6d80';GOLD='#b9561e';PALE='#dae4ed'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.labelcolor':INK,'text.color':INK,
                     'xtick.color':INK,'ytick.color':INK,'axes.edgecolor':'#708090','axes.linewidth':.7,
                     'axes.spines.right':False,'axes.spines.top':False,'pdf.fonttype':42,'svg.fonttype':'none'})
def simple(ax):
    ax.set_axisbelow(True)
    ax.grid(axis='y',color=PALE,linewidth=.7)
    ax.tick_params(length=3,pad=5)
def save(fig,nm):
    fig.savefig(FIG/(nm+'.pdf'),bbox_inches='tight')
    fig.savefig(FIG/(nm+'.svg'),bbox_inches='tight')
    fig.savefig(FIG/(nm+'.png'),dpi=180,bbox_inches='tight')
    plt.close(fig)
def heading(fig,x,y,tag,label,sub):
    fig.text(x-.026,y,tag,fontsize=13,weight='bold',ha='right',va='top',color=BLUE)
    fig.text(x-.017,y,label,fontsize=12.5,weight='bold',va='top')
    fig.text(x-.017,y-.035,sub,fontsize=9.8,color=QUIET,va='top')

def matrices(ax,sites,secondary=False):
    mat=np.zeros((3,3))
    captions={}
    for i,e in enumerate([3,2,1]):
        for j,k in enumerate([1,2,3]):
            q=sites[(sites.early==e)&(sites.k36==k)]
            a=int(q.relative_new.sum())
            mat[i,j]=100*a/len(q) if secondary else q.me3_d.mean()
            captions[(i,j)]=f'{a}/{len(q)} sites' if secondary else f'n = {len(q)}'
    m=LinearSegmentedColormap.from_list('mine',['#f0f5f7','#a8d1d1','#1a677d']) if not secondary else LinearSegmentedColormap.from_list('mine',['#f5eff2','#d69fb9',AUB])
    low,high=(0,6) if secondary else (0.2,0.95)
    ax.imshow(mat,vmin=low,vmax=high,cmap=m,interpolation='none',aspect='auto')
    for i in range(3):
        for j in range(3):
            c='white' if (mat[i,j]-low)/(high-low)>.77 else INK
            label=(f'{mat[i,j]:.2f}%' if secondary else f'+{mat[i,j]:.2f}')
            ax.text(j,i-.10,label,ha='center',va='center',weight='bold',fontsize=15,color=c)
            ax.text(j,i+.20,captions[(i,j)],ha='center',va='center',fontsize=9.2,color=c)
    for k in (.5,1.5):
        ax.axhline(k,color='white',lw=2.2)
        ax.axvline(k,color='white',lw=2.2)
    ax.set_xticks(range(3),['Low','Middle','High'])
    ax.set_yticks(range(3),['High','Middle','Low'])
    ax.set_xlabel('Adult H3K36me2 change',labelpad=6)
    ax.set_ylabel('P12 H3K27me3 change',labelpad=8)
    ax.tick_params(length=0,pad=6)
    for s in ax.spines.values():s.set_visible(False)

def main():
    sites=read(TAB/'joint_sites_all.tsv.gz')
    ref=read(TAB/'joint_references_all.tsv')
    cut=ref.query('group=="reference" and quantile==0.1').threshold.item()
    sides={lab:read(TAB/f'joint_samples_{lab}.tsv.gz').query('test=="combined" and mode=="loc" and window=="local"') for lab in ('training','holdout','all')}
    effect={lab:read(TAB/f'joint_ratio_{lab}.tsv.gz').query('test=="combined" and mode=="loc" and window=="local"').iloc[0] for lab in sides}
    # Verify all plotted quantities against the supplied source tables.
    base=read(TAB/'joint_groups_all.tsv').set_index('group')
    for (e,k),x in sites.groupby(['early','k36']):
        q=base.loc[f'early{e}_k36{k}']
        assert q.n==len(x) and q.consensus_new==x.relative_new.sum()
        np.testing.assert_allclose(q.avg,x.me3_d.mean(),atol=1e-6)
    fig=plt.figure(figsize=(13.2,9.1))
    fig.text(.052,.977,'Which active H2AK119ub gains become H3K27me3 peaks?',weight='bold',fontsize=18,va='top')
    fig.text(.052,.932,'4,752 sites in cerebellum   |   Mutant minus control within each age   |   Groups defined on 14 autosomes and tested on 5 more',
             color=QUIET,fontsize=10.7,va='top')
    heading(fig,.093,.874,'A','Average H3K27me3 change in adults','Mean change in log₂(1 + normalized signal) over ±2 kb')
    heading(fig,.584,.874,'B','New adult H3K27me3 consensus peaks','Fraction with a mutant peak spanning the gain summit')
    matrices(fig.add_axes([.100,.548,.370,.238]),sites)
    matrices(fig.add_axes([.591,.548,.370,.238]),sites,True)
    heading(fig,.093,.430,'C','Most increases stay below reference peaks','Adult mutant signal relative to late H3K27me3 reference')
    heading(fig,.584,.430,'D','The difference persists after matching','Genotype effect on the H3K27me3 signal ratio, ±2 kb')
    ax=fig.add_axes([.100,.135,.370,.200])
    simple(ax)
    chosen=(sites.early==3)&(sites.k36==1)
    other=(sites.early==1)&(sites.k36==3)
    source=[]
    for nm,sel,col in [('High P12, low K36',chosen,AUB),('Low P12, high K36',other,BLUE)]:
        x=np.sort(sites.loc[sel,'ref_mut'].to_numpy())
        levels=np.unique(np.r_[.004,x[(x>.004)&(x<2.6)],2.6])
        p=(len(x)-np.searchsorted(x,levels,side='left'))/len(x)
        ax.step(levels,p,color=col,lw=2,where='pre',label=f'{nm}   (n = {len(x)})')
        source.append(pd.DataFrame(dict(group=nm,level=levels,fraction=p)))
    write(pd.concat(source),TAB/'survival_plot.tsv')
    ax.axvline(cut,color=QUIET,lw=1.0,ls='--',ymax=.62)
    ax.text(cut*1.10,.57,'Reference\n10th percentile',ha='left',va='top',fontsize=9.5,color=QUIET)
    ax.set_xscale('log');ax.set_xlim(.004,2.6);ax.set_ylim(-.015,1.025)
    ax.set_xticks([.01,.03,.1,.3,1,2],['1%','3%','10%','30%','100%','200%'])
    ax.set_yticks([0,.25,.5,.75,1]);ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.set_xlabel('Signal as a percentage of the reference median',labelpad=6)
    ax.set_ylabel('Sites at or above threshold',labelpad=6)
    ax.legend(frameon=False,loc='upper right',fontsize=9.1,handlelength=1.6)
    ax=fig.add_axes([.628,.135,.333,.200])
    simple(ax)
    ax.axvline(0,color=QUIET,lw=1)
    row=[]
    for j,(lab,yy,name) in enumerate([('training',2,'14 training'),('holdout',1,'5 reserved'),('all',0,'All 19')]):
        data=sides[lab].set_index('track')
        dev=(data.loc[tracknames('me3','mut'),'log2contrast'].to_numpy()-data.loc[tracknames('me3','ctrl'),'log2contrast'].to_numpy())
        center=effect[lab]
        np.testing.assert_allclose(dev.mean(),center.ratioD)
        ax.errorbar(center.ratioD,yy+.07,xerr=[[center.ratioD-center.ratio_low],[center.ratio_high-center.ratioD]],
                    fmt='o',ms=6,color=INK,ecolor=INK,lw=1.6,capsize=3)
        ax.scatter(dev,yy+np.array([-.185,-.12,-.185,-.12]),color=AUB,s=21,alpha=.90,zorder=4,edgecolor='white',lw=.4)
        ax.text(2.06,yy+.03,f'{center.ratioD:+.2f}',va='center',ha='left',fontsize=10.5,weight='bold')
        row.extend([dict(group=lab,track_pair=n+1,ratioD=v) for n,v in enumerate(dev)])
    write(pd.DataFrame(row),TAB/'paired_plot.tsv')
    ax.set_xlim(-.12,2.44);ax.set_ylim(-.43,2.5)
    ax.set_yticks([2,1,0],['14 training','5 reserved','All 19'])
    ax.set_xlabel('Change in log₂(high P12, low K36 / opposite)',labelpad=6)
    ax.set_xticks([0,.5,1,1.5,2],['0','+0.5','+1','+1.5','+2'])
    fig.text(.052,.040,'P12 and adult mark differences define the lower, middle and upper thirds. The reference is a separate set of late H3K27me3 peaks.',
             color=QUIET,fontsize=9.3)
    fig.text(.052,.017,'Panel D compares sites with similar H2AK119ub and H3K27ac changes. Dark points show means and 95% t intervals. Purple points show four adult library pairs.',
             color=QUIET,fontsize=9.3)
    save(fig,'joint')
if __name__=='__main__':main()
