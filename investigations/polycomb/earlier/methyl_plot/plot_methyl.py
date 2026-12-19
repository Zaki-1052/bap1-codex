# investigations/polycomb/code/plot_methyl.py
"""Observed co-variation, frequencies and held prediction on all and long genes."""
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

from plot_joint import AUB,BLUE,INK,PALE,QUIET,GOLD,TAB,plt,read,save,write
from plot_timing import panel

MODEL='coding_map30_depth_main'
LIGHT='#dfe7ed'
MUTED='#7995a8'


def scatter(ax,x,tag):
    full=tag=='all'
    color=MUTED if full else BLUE
    ref=read(TAB/'coding_methyl_associations.tsv')
    q=ref[(ref.model==MODEL)&(ref.group==tag)&(ref.predictor=='me1')&(ref.outcome=='adult')].iloc[0]
    assert len(x)==q.n
    np.testing.assert_allclose(np.corrcoef(x.me1,x.adult)[0,1],q.pearson)
    assert x.me1.between(-3.1,3.1).all() and x.adult.between(-3.5,5.4).all()
    ax.axhline(0,color='#758996',lw=.8,zorder=0)
    ax.axvline(0,color='#758996',lw=.8,zorder=0)
    ax.scatter(x.me1,x.adult,s=6 if full else 10,alpha=.18 if full else .48,
               color=color,linewidths=0,rasterized=True)
    order=pd.qcut(x.me1,10,labels=False)
    curve=x.groupby(order.rename('decile')).agg(n=('id','size'),x=('me1','mean'),y=('adult','mean')).reset_index()
    ax.plot(curve.x,curve.y,color=GOLD,marker='o',lw=1.7,markersize=5.5,
            markeredgecolor='white',markeredgewidth=.6,zorder=4)
    ax.set_xlim(-3.1,3.1);ax.set_ylim(-3.5,5.4)
    ax.set_xticks(range(-3,4));ax.set_yticks([-3,-2,-1,0,1,2,3,4,5])
    ax.set_ylabel('H3K27me3 log₂ fold change')
    ax.set_xlabel('H3K27me1 log₂ fold change')
    ax.text(.035,.94,f'Pearson r = {q.pearson:.3f}'.replace('-','−'),transform=ax.transAxes,ha='left',va='top',
            color=INK,weight='bold',fontsize=11)
    ax.text(.035,.842,f'Held Q² = {q.R2cv:.3f}',transform=ax.transAxes,ha='left',va='top',color=QUIET)
    return curve.assign(group=tag)


def rates(ax,d):
    q=np.quantile(d.me1,[.25,.50,.75])
    group=np.searchsorted(q,d.me1,side='left')
    group[d.me1>=q[2]]=3
    y=d.assign(gain=(d.adult>0)&(d.q_adult<.05),loss=(d.adult<0)&(d.q_adult<.05),quartile=group)
    t=y.groupby('quartile').agg(total=('id','size'),gain=('gain','sum'),loss=('loss','sum'),
           first=('me1','min'),last=('me1','max'),mean=('adult','mean')).reset_index()
    t['other']=t.total-t.gain-t.loss
    np.testing.assert_array_equal(t.gain.iloc[[0,3]],[211,12])
    np.testing.assert_array_equal(t.loss.iloc[[0,3]],[4,53])
    assert t.total.sum()==1471 and t.gain.sum()==322 and t.loss.sum()==139
    inds=np.arange(4)[::-1]
    z=np.zeros(4)
    for label,color,full in [('gain',AUB,'Gain'),('other',LIGHT,'No call'),('loss',BLUE,'Loss')]:
        width=100*t[label].to_numpy()/t.total.to_numpy()
        ax.barh(inds,width,left=z,color=color,height=.62,label=full,edgecolor='white',linewidth=.5)
        z+=width
    for index,r in enumerate(t.itertuples(index=False)):
        ax.text(103,3-index,f'{r.gain:3,d}   /   {r.loss:2,d}',va='center',ha='left',color=INK,fontsize=9.7)
    ax.text(103,3.53,'Gain / loss',va='center',ha='left',color=QUIET,fontsize=9.4)
    ax.set_yticks(inds,[f'{a}  ({b})' for a,b in zip(['Low','Q2','Q3','High'],t.total,strict=True)])
    ax.set_xticks([0,25,50,75,100],[f'{i}%' for i in [0,25,50,75,100]])
    ax.set_xlim(0,129);ax.set_ylim(-.52,3.74)
    ax.spines['bottom'].set_bounds(0,100)
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y',length=0,pad=4)
    ax.legend(loc='upper left',ncol=3,bbox_to_anchor=(0,1.05),frameon=False,fontsize=9.3,
              borderaxespad=0,handlelength=1.15,columnspacing=1.2,handletextpad=.4)
    ax.set_xlabel('Adult H3K27me3 calls in H3K27me1 quarters',labelpad=6)
    return t


def predictions(ax):
    f=read(TAB/'me1_prediction_initial_summary.tsv')
    q=f[(f.outcome=='adult')&(f.version=='pooled')&(f.model=='me1')]
    names=['measured','short','long','within_inner']
    labels=['All genes','Short, expressed','Long, expressed','Within long genes']
    u=q.set_index('scope').loc[names]
    assert u.genes.to_list()==[17332,5999,1471,1451]
    ax.axvline(0,color=PALE,lw=1.3)
    for i,r in enumerate(u.itertuples()):
        loc=3-i
        color=BLUE if i==2 else INK
        ax.plot([r.chr_lo,r.chr_hi],[loc]*2,c=color,lw=2.,solid_capstyle='round')
        ax.scatter([r.Q2],[loc],s=48,c=color,edgecolors='white',linewidths=.6,zorder=4)
        ax.text(r.chr_hi+.014,loc,f'{r.Q2:.3f}',color=color,ha='left',va='center',size=9.8,
                weight='bold' if i==2 else 'normal')
    ax.set_ylim(-.52,3.74);ax.set_xlim(-.015,.55)
    ax.set_yticks(range(3,-1,-1),labels)
    ax.set_xticks(np.arange(0.,.51,.1))
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y',length=0,pad=5)
    ax.grid(axis='x',color=PALE,lw=.65)
    ax.set_axisbelow(True)
    ax.set_xlabel('Q² on held autosomes',labelpad=6)
    return u.reset_index()


def run():
    d=read(TAB/'coding_methyl_forms.tsv.gz').dropna(subset=['me1','adult'])
    long=d[d.expressed&d.gene_bp.ge(100000)]
    fig=plt.figure(figsize=(12.5,9.3))
    fig.text(.035,.975,'H3K27me1 predicts H3K27me3 change more strongly across long genes',
            ha='left',va='top',fontsize=16.5,weight='bold')
    fig.text(.035,.935,'Adult cerebellum  ·  Bap1 mutant relative to control  ·  Four samples per genotype for each histone mark',
            ha='left',va='top',fontsize=10.7,color=QUIET)
    panel(fig,.036,.88,'A','All measured coding spans','17,332 genes. Orange points are means in ten H3K27me1 bins.')
    panel(fig,.545,.88,'B','Expressed genes at least 100 kb long','1,471 genes from the same experiments. Both axes match panel A.')
    a=scatter(fig.add_axes([.093,.535,.371,.263]),d,'all')
    b=scatter(fig.add_axes([.595,.535,.371,.263]),long,'long_expressed')
    panel(fig,.036,.43,'C','Large H3K27me3 increases cluster in the low quarter','Gene counts appear in parentheses. Calls use FDR <0.05.')
    panel(fig,.545,.43,'D','Prediction varies with the genomic unit','Mean log counts. Bars give 95% chromosome intervals.')
    c=rates(fig.add_axes([.112,.163,.36,.175]),long)
    e=predictions(fig.add_axes([.679,.163,.288,.175]))
    fig.text(.036,.070,'A–C use collection-adjusted edgeR estimates. D predicts the local or gene response from H3K27me1 change alone.',
             color=QUIET,size=9.4)
    fig.text(.036,.042,'Within-gene estimates compare 11,509 internal 25 kb blocks in 1,451 genes. Read depth and chromatin state also differ with gene length.',
             color=QUIET,size=9.4)
    write(pd.concat([a,b],ignore_index=True),TAB/'methyl_plot_deciles.tsv')
    write(c,TAB/'methyl_plot_quarters.tsv')
    write(e,TAB/'methyl_plot_prediction.tsv')
    save(fig,'methyl_genes')


if __name__=='__main__':
    run()

