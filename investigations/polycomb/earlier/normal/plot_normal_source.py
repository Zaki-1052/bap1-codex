# investigations/polycomb/code/plot_normal_source.py
"""Two summaries of the submitted normal-cerebellum Fig. 8C workbook data."""
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
from scipy.stats import rankdata, spearmanr

from plot_joint import AUB, BLUE, GOLD, INK, PALE, QUIET, TAB, plt, save, read, write
from plot_timing import panel


def rows():
    z=read(TAB/'parmar_sheet8_rows.tsv.gz')
    n=len(z)
    assert n==15419 and z.excel_row.tolist()==list(range(2,n+2))
    m=z[['me1_1','me1_2']].mean(axis=1).to_numpy()
    r=z[['rna1','rna2']].mean(axis=1).to_numpy()
    bins=np.zeros(n,dtype=int)
    use=r>0
    bins[use]=np.ceil(rankdata(r[use])*10/use.sum()).astype(int)
    x=z.assign(mean_me1=m,mean_RNA=r,stratum=bins)
    d=read(TAB/'parmar_figure8_bins.tsv')
    q=x.groupby('stratum')
    for f,check in [('n',q.size()),('rna_median',q.mean_RNA.median()),('me1_median',q.mean_me1.median()),
                    ('me1_p25',q.mean_me1.quantile(.25)),('me1_p75',q.mean_me1.quantile(.75))]:
        np.testing.assert_allclose(d[f],check,atol=1.e-8)
    for k in ['me1_1','me1_2']:
        d[k]=q[k].median().to_numpy()
    survey=read(TAB/'parmar_figure8_correlations.tsv')
    ref=survey[(survey.group=='all')&(survey.H3K27me1=='mean')&(survey.RNA=='mean')].iloc[0]
    np.testing.assert_allclose([np.corrcoef(m,r)[0,1],spearmanr(m,r).statistic],[ref.pearson,ref.spearman],atol=1.e-10)
    write(x[['excel_row','mean_me1','mean_RNA','stratum']],TAB/'parmar_figure8_points.tsv.gz')
    write(d,TAB/'parmar_figure8_plot.tsv')
    return x,d,ref


def run():
    x,d,ref=rows()
    fig=plt.figure(figsize=(12.8,6.45))
    fig.text(.038,.955,'H3K27me1 rises with low RNA abundance, then levels off',
             weight='bold',color=INK,fontsize=18,va='top')
    fig.text(.038,.888,'Normal adult mouse cerebellum   ·   15,419 observations in the Parmar et al. Fig. 8C source table',
             color=QUIET,size=11.,va='top')
    panel(fig,.04,.785,'A','All observations in the submitted units','Each point averages the two columns per assay.')
    panel(fig,.535,.785,'B','The same observations grouped by RNA','Thick bars span the middle 50% of the H3K27me1 values.')
    a=fig.add_axes([.105,.254,.345,.395])
    b=fig.add_axes([.604,.254,.365,.395])
    a.scatter(x.mean_me1,x.mean_RNA,s=11,c=BLUE,alpha=.45,rasterized=True,linewidth=0)
    a.set_xlabel('Gene body H3K27me1 signal',labelpad=5)
    a.set_ylabel('Exonic RNA abundance')
    a.set_xlim(-1200,1.04*x.mean_me1.max())
    a.set_ylim(-.02*x.mean_RNA.max(),1.07*x.mean_RNA.max())
    a.text(.95,.94,f'Pearson r = {ref.pearson:.3f}\nSpearman ρ = {ref.spearman:.3f}',
           transform=a.transAxes,va='top',ha='right',color=INK,fontsize=10.5,weight='bold')
    a.set_xticks([0,20000,40000,60000,80000])
    b.axvline(.5,lw=.8,ls='--',color=QUIET,zorder=0)
    b.vlines(d.group,d.me1_p25,d.me1_p75,color='#a8c6d7',lw=7,zorder=1)
    b.plot(d.group,d.me1_median,lw=1.25,color=INK,zorder=2)
    b.scatter(d.group,d.me1_median,marker='o',s=33,lw=.6,edgecolor='white',color=INK,zorder=3)
    b.scatter(d.group-.23,d.me1_1,marker='s',s=22,linewidths=0,color=GOLD,zorder=3)
    b.scatter(d.group+.23,d.me1_2,marker='^',s=28,linewidths=0,color=AUB,zorder=3)
    b.set_xticks(d.group,['Zero']+[str(i) for i in range(1,11)])
    b.set_xlim(-.6,10.6)
    b.set_ylim(0,8600)
    b.set_xlabel('RNA decile among positive observations',labelpad=5)
    b.set_ylabel('Gene body H3K27me1 signal')
    entries=[Line2D([],[],marker=k,linestyle='none',ms=5,color=color,label=l)
            for k,color,l in [('o',INK,'Median of means'),('s',GOLD,'Column 1'),('^',AUB,'Column 2')]]
    b.legend(handles=entries,loc='lower left',bbox_to_anchor=(-.035,1.005),ncol=3,frameon=False,
                    handletextpad=.2,columnspacing=.8,fontsize=9)
    metric=FuncFormatter(lambda x,i:f'{x:,.0f}')
    for ax in [a,b]:
        ax.yaxis.set_major_formatter(metric)
        ax.set_axisbelow(True)
        ax.grid(axis='y',lw=.6,color=PALE)
        ax.tick_params(labelsize=9)
    a.xaxis.set_major_formatter(metric)
    fig.text(.04,.105,'Panel B separates 3,656 rows with zero mean RNA. Each positive decile contains 1,176 or 1,177 observations.',
             color=QUIET,fontsize=9.8)
    fig.text(.04,.058,'Squares and triangles show the separate H3K27me1 medians in the same RNA bins. These are new summaries of S3 Table, sheet 8C.',
              color=QUIET,fontsize=9.8)
    save(fig,'normal_source')


if __name__=='__main__':
    run()

