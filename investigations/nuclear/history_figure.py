# investigations/nuclear/history_figure.py
"""Show both the concordance of independent histories and what distinguishes residual rankings."""
from common import *
from graphics import *
from matplotlib.colors import LogNorm
from scipy.stats import spearmanr

HERE=Path(__file__).resolve().parent
TAB=HERE/'results'
PANEL=[('Frank','#6b4591','P60 vs P7  ·  whole cerebellum'),('Zhao','#087e73','P20 vs P10  ·  labeled granule lineage')]


def main():
    d=read(TAB/'normal_lineage_scores.tsv.gz')
    t=read(TAB/'history_balances.tsv.gz')
    s=read(TAB/'history_matched.tsv.gz')
    sub=read(TAB/'temporal_split_effects.tsv.gz')
    fig,ax=plt.subplots(2,2,figsize=(12.3,8.3))
    fig.subplots_adjust(left=.095,right=.984,top=.810,bottom=.156,hspace=.58,wspace=.335)
    fig.text(.02,.961,'Two windows of normal activation distinguish different Bap1 responses',fontsize=16.2,fontweight='bold')
    fig.text(.02,.92,'36,419 distal sites with independent P14 acetylation   /   Each history compares higher versus lower normal change',color=SOFT,fontsize=10.7)
    fig.legend(handles=[Line2D([0],[0],color=col,lw=2.5,label=text) for k,col,text in PANEL],
                  ncols=2,loc='lower left',bbox_to_anchor=(.473,.853),fontsize=9.3,columnspacing=1.5,handlelength=2.)
    a=ax[0,0]
    panel(a,'A','The two H3K27ac rankings usually agree')
    points=a.hexbin(d.Zhao,d.Frank,gridsize=(65,43),norm=LogNorm(),cmap='Blues',mincnt=1,
                    linewidths=.1,edgecolors='face',rasterized=True)
    a.axhline(0,color=SOFT,lw=.6,alpha=.6)
    a.axvline(0,color=SOFT,lw=.6,alpha=.6)
    bar=fig.colorbar(points,ax=a,shrink=.84,pad=.03)
    bar.set_label('Sites per hexagon',fontsize=8.9)
    a.text(.03,.91,f'Spearman ρ = {spearmanr(d.Zhao,d.Frank).statistic:.3f}',transform=a.transAxes,fontweight='bold')
    a.set_ylabel('P60 vs P7  (log₂ ratio)')
    a.set_xlabel('P20 vs P10  (log₂ ratio)')
    b=ax[0,1]
    panel(b,'B','Normal accessibility at the selected sites')
    reference(b);zero(b)
    order=[('P07','prog'),('P07','diff'),('P07','mature'),('P14','diff'),('P14','mature'),('P63','mature')]
    x=np.arange(len(order))
    for j,(key,col,_) in enumerate(PANEL):
        subset=t[(t.target==key)&(t.model=='raw')].set_index('mark')
        for sex,marker in [('F','o'),('M','s')]:
            vals=subset.loc[[a+'_'+sex+'_'+k for a,k in order],'log_ratio']
            b.plot(x+(j-.5)*.24+(-.04 if sex=='F' else .04),vals,ls='none',marker=marker,mec='white',mew=.4,ms=6.2,color=col)
    b.set_xticks(x,['P7\nprecursor','P7\ndiff.','P7\nmature','P14\ndiff.','P14\nmature','P63\nmature'],fontsize=8.3)
    b.set_ylabel('Normal granule accessibility\nlog₂ (higher / lower)')
    b.set_ylim(-1.22,.89)
    b.legend(handles=[Line2D([0],[0],color=INK,ls='none',marker=k,ms=5,label=l) for k,l in [('o','Female'),('s','Male')]],
             ncols=2,loc='upper left',fontsize=8.6,columnspacing=1,handlelength=.8)
    b.set_xlabel('Normal snATAC-seq reference')
    report=[]
    for j,(mark,meth,title,ylab) in enumerate([('ac','ratio','C   Adult H3K27ac','Genotype difference in log₂ ratio'),
                  ('core_sum','mean','D   Adult modified CG at the center','Genotype difference in the contrast\n(percentage points)')]):
        a=ax[1,j]
        a.set_title(title,loc='left')
        zero(a);reference(a)
        for i,(target,col,_) in enumerate(PANEL):
            vals=s[(s.target==target)&(s.stage=='adult')&(s.mark==mark)&(s.method==meth)].set_index('model')
            for k,model in enumerate(['raw','sequence','all_measured']):
                y=vals.loc[model]
                a.errorbar(k+(i-.5)*.28,y.delta,[[y.delta-y.lo],[y.hi-y.delta]],fmt='o',color=col,lw=1.4,ms=6,capsize=2)
                report.append(dict(target=target,mark=mark,model=model,n_high=y.n_high,n_low=y.n_low,
                                   ess1=y.ess_high,ess0=y.ess_low,delta=y.delta,lo=y.lo,hi=y.hi))
            r=sub[(sub.target==target)&(sub.model=='study_both')&(sub.stage=='adult')&(sub.mark==mark)&(sub.method==meth)]
            assert len(r)==4
            groups_with_mean(a,3+(i-.5)*.30,r.delta,col,jit=.083,size=28)
            report.append(dict(target=target,mark=mark,model='study_both',ess1=r.ess_high.min(),ess0=r.ess_low.min(),
                               delta=r.delta.mean(),min_split=r.delta.min(),max_split=r.delta.max()))
        a.set_xticks(range(4),['Other\nhistory','+ strength\nand DNA sequence','+ independent\ncell profiles','+ lab control\nsplits'],fontsize=8.4)
        a.set_ylabel(ylab)
        a.set_xlim(-.48,3.46)
    write(pd.DataFrame(report),TAB/'history_figure.tsv',float_format='%.11g')
    fig.text(.02,.066,'B–D compare the highest and lowest fifths of one history at similar P14 signal and values of the other history. The two contrasts use different sites.',fontsize=9,color=SOFT)
    fig.text(.02,.039,'C and D show mutant − control in each contrast. The first three columns give 95% library intervals for five (C) or four (D) samples per genotype.',fontsize=9,color=SOFT)
    fig.text(.02,.012,'The last column shows four overlapping splits. Lab controls used for matching were withheld from evaluation. D sums classified 5mCG and 5hmCG.',fontsize=9,color=SOFT)
    save(fig,HERE/'figures/history')


if __name__=='__main__':main()
