# investigations/assay_model/power_figure.py
"""Show the precision issue, the size of its effect and a quantitative counterexample."""
from common import *
from graphics import *
from matplotlib.ticker import FuncFormatter
from matplotlib import patches

HERE=Path(__file__).resolve().parent
TAB=HERE/'results'
COUNT=['binomial','scaled','edgeR','arcsine','unweighted']
NAMES=['Binomial','Scaled Wald','edgeR QL','Pool fractions, transformed','Pool fractions, raw']
COLLAB=[('5mCG',MC),('5hmCG',HMC)]


def counts(ax,t,stage):
    labels=list(zip(COUNT,NAMES))
    if stage=='adult':labels=[labels[i] for i in [0,3,4]]
    q=t.query("unit=='genes' and subset=='autosomes'").set_index(['model','mark'])
    limit=5600 if stage=='P12' else 11900
    for i,(model,name) in enumerate(labels):
        for j,mark in enumerate(['mc','hmc']):
            n=q.loc[(model,mark),'called']
            a=i+(j-.5)*.33
            ax.barh(a,n,height=.285,color=COLLAB[j][1],edgecolor='none')
            ax.text(n+.012*limit,a,f'{n:,}',va='center',fontsize=8.5)
    ax.set_yticks(range(len(labels)),[s[1] for s in labels])
    ax.invert_yaxis()
    ax.set_xlim(0,limit*1.05)
    ax.set_xticks([0,1000,2000,3000,4000,5000] if stage=='P12' else [0,3000,6000,9000,12000])
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,p:f'{int(x):,}'))
    ax.grid(axis='x',color=GRID,lw=.6);ax.set_axisbelow(True)
    ax.set_xlabel('Autosomal gene intervals at q < 0.05')


def main():
    early=read(TAB/'P12_exact_tested.tsv')
    late=read(TAB/'adult_rounded_tested.tsv')
    phi=read(TAB/'P12_genes_published_dispersion.tsv')
    cohort=read(TAB/'adult_rounded_enrichment.tsv')
    fig,ax=plt.subplots(2,2,figsize=(12.3,7.9),gridspec_kw={'width_ratios':[.92,1.16]})
    fig.subplots_adjust(left=.08,right=.985,bottom=.16,top=.818,wspace=.54,hspace=.57)
    fig.text(.018,.963,'How much does the uncertainty model change the result?',fontsize=17,fontweight='bold')
    fig.text(.018,.921,'Four pooled libraries per genotype at each age. Each library comes from three cerebella.',fontsize=10,color=SOFT)
    fig.legend(handles=[patches.Patch(facecolor=c,label=l) for l,c in COLLAB],loc='upper left',
               bbox_to_anchor=(.011,.904),ncols=2,frameon=False)
    a=ax[0,0]
    panel(a,'A','Variation between P12 pools')
    levels=['lt50','50to199','200to999','ge1000']
    for j,m in enumerate(['mc','hmc']):
        d=phi.query("design=='genotype' and mark==@m").set_index('context').loc[levels]
        a.plot(range(4),d.median_phi.to_numpy(),marker='o',c=COLLAB[j][1],lw=2.5)
    a.set_xticks(range(4),[k+'\n'+f'n = {n:,}' for k,n in zip(['<50','50–199','200–999','≥1,000'],d.n)],fontsize=8)
    a.set_xlabel('CpGs in a gene interval')
    a.set_ylabel('Median Pearson dispersion')
    a.set_xlim(-.28,3.32);a.set_ylim(0,3.65)
    a.axhline(1,color=SOFT,lw=1,ls=(0,(3,3)))
    a.text(.25,.39,'Fixed model uses 1',color=SOFT,fontsize=8.5)
    reference(a)
    a=ax[0,1];panel(a,'B','P12  ·  20,098 genes');counts(a,early,'P12')
    a=ax[1,1];panel(a,'D','Adult  ·  20,109 genes');counts(a,late,'adult')
    a=ax[1,0];panel(a,'C','Adult 5mCG gain by H2AK119ub status')
    q=cohort.query("mark=='mc' and selection=='K119ub_Up'").set_index('model')
    keys=['binomial','arcsine','unweighted','all']
    for i,s in enumerate(keys):
        row=q.loc[s]
        low=row.ref_risk*100
        high=row.risk*100
        a.plot([low,high],[i,i],lw=2,c=GRID,zorder=1)
        a.scatter([low],[i],s=40,c=SOFT,zorder=2,marker='s')
        a.scatter([high],[i],s=45,c=MC,zorder=2)
        a.text(low-2.1,i,f'{low:.1f}',fontsize=7.8,va='center',ha='right')
        a.text(high+2.1,i,f'{high:.1f}',fontsize=7.8,va='center')
    a.set_yticks(range(4),['Binomial','Transformed','Raw fractions','Any increase'])
    a.set_xticks([0,20,40,60]);a.set_xlim(-4,79)
    a.set_ylim(3.55,-1.0)
    a.set_xlabel('Peaks with a 5mCG increase (%)')
    a.grid(axis='x',lw=.6,color=GRID);a.set_axisbelow(True)
    a.legend(handles=[Line2D([],[],marker='s',color=SOFT,ls='none',label='Other, n = 19,085'),
                    Line2D([],[],marker='o',color=MC,ls='none',label='Gains, n = 16,471')],
                    loc='lower left',bbox_to_anchor=(.0,.875),ncols=2,fontsize=8,borderaxespad=0,handletextpad=.3)
    fig.text(.018,.060,'A–B   Unrounded P12 counts. The scaled Wald test allows extra dispersion. Panel A shows dispersion before flooring at 1.',color=SOFT,fontsize=9)
    fig.text(.018,.033,'C–D   Adult pool estimates use rounded fractions. In C, the first three rows apply q < 0.05. “Other” means H2AK119ub did not meet the cutoff.',color=SOFT,fontsize=9)
    save(fig,HERE/'figures'/'dispersion')

if __name__=='__main__':main()
