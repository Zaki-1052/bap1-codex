# reviews/synthesis_region_check/code/plot.py
"""Render the 2×2 correlation table with both independent female DNA contrasts visible."""
import numpy as np
import pandas as pd
from scipy.stats import t
from importlib.metadata import version
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import matplotlib.pyplot as plt
from shared import ALL, OUT, PORTABLE, panel, calculate, pilot_panel, table, emit
from shape import RANK_EDGES

NAVY='#102f47'
SLATE='#435c72'
LIGHT='#d8e2eb'
TOTAL='#155c95'
SHARE='#903f73'
plt.rcParams.update({'font.family':'DejaVu Sans','axes.spines.right':False,'axes.spines.top':False,
                     'axes.spines.left':False,'pdf.fonttype':42,'svg.fonttype':'none',
                     'svg.hashsalt':'bap1-region','axes.labelsize':10.5,'font.size':10})
COLUMNS=['emseq_CAC','P13_change']
OUTCOMES=['F_T','F_share']

def make_data():
    x=calculate(panel())
    z=pilot_panel(x.loc[x.valid])
    q=table(PORTABLE/'quantile_means.tsv')
    r=table(PORTABLE/'metric_sensitivity.tsv')
    lines=[]
    for a in COLUMNS:
        label=pd.cut(z[a].rank(pct=True)*100,RANK_EDGES,right=True,labels=False,include_lowest=True)
        for b in OUTCOMES:
            for j,d in z.groupby(label):
                key=b[2:]
                lo,hi=RANK_EDGES[j],RANK_EDGES[j+1]
                n=len(d)
                age1=d['F1_'+key].mean()
                age2=d['F2_'+key].mean()
                mean=(age1+age2)/2
                np.testing.assert_allclose(d[b].mean(),mean,atol=1e-10)
                omitted=np.array([d.loc[d.chrom.ne(c),b].mean() for c in ALL])
                half=t.ppf(.975,18)*np.sqrt(18)*omitted.std()
                if a=='emseq_CAC':
                    old=q.loc[(q.exposure==a)&(q.outcome==b)&(q.low_percent==lo)].iloc[0]
                    np.testing.assert_allclose([n,mean,mean-half,mean+half],[old.n,old.mean_y,old.genome_lo,old.genome_hi],atol=1e-10)
                metrics=r[(r.population=='all')&(r.x==a)&(r.y==b)].iloc[0]
                np.testing.assert_allclose(z[a].corr(z[b]),metrics.pearson,atol=1e-10)
                lines.append([a,b,lo,hi,(lo+hi)/2,n,d[a].min(),d[a].max(),d[a].mean(),
                              mean,mean-half,mean+half,age1,age2,metrics.pearson,metrics.spearman])
    tab=pd.DataFrame(lines,columns=['exposure','response','percentile_lo','percentile_hi','percentile_mid','bins','min_x','max_x','mean_x',
                                   'effect','low','high','F1','F2','pearson_r','spearman_rho'])
    s=tab.groupby(['exposure','response']).agg(n=('bins','sum'),smallest=('bins','min'),largest=('bins','max'),
                                              l=('low','min'),h=('high','max'),y1=('F1','min'),y2=('F2','max'))
    print(s.round(4).to_string())
    assert s.n.eq(85645).all()
    return tab

def render(data):
    fig,panels=plt.subplots(2,2,figsize=(12.8,8),facecolor='white',sharey='row')
    fig.subplots_adjust(left=.103,right=.975,bottom=.2,top=.735,hspace=.205,wspace=.10)
    fig.text(.036,.937,'Total modified CG tracks CAC changes. Its 5hmCG share tracks PC1.',
             fontsize=16.4,fontweight='bold',color=NAVY)
    fig.text(.036,.894,'Adult female cerebellar DNA responses across 85,645 autosomal 25 kb bins, ordered separately by each measurement.',
             fontsize=11.0,color=SLATE)
    fig.text(.036,.853,'All changes are Bap1 mutant minus control. CG changes use percentage points. Bars show 95% chromosome jackknife intervals.',
             fontsize=10.1,color=SLATE)
    labels=['Adult male pilot EM-seq change in protected CAC','P13 Hi-C change in compartment score (PC1)']
    axes=['Total modified CG','5hmCG share']
    for i,b in enumerate(OUTCOMES):
        color=[TOTAL,SHARE][i]
        allpoints=data[data.response==b][['low','high','F1','F2']].to_numpy()
        minimum=allpoints.min()
        span=allpoints.max()-minimum
        for j,a in enumerate(COLUMNS):
            ax=panels[i,j]
            d=data.loc[(data.exposure==a)&(data.response==b)]
            xx=d.percentile_mid
            yy=d.effect
            ax.set_ylim(minimum-.11*span,allpoints.max()+.21*span)
            ax.set_xlim(-2,102)
            ax.set_xticks([0,20,40,60,80,100])
            ax.yaxis.set_major_locator(MaxNLocator(nbins=5,steps=[1,2,2.5,5,10]))
            ax.spines['bottom'].set_color(LIGHT)
            ax.tick_params(colors=SLATE,labelsize=9.5,left=False,length=3)
            ax.set_axisbelow(True)
            ax.grid(axis='y',color=LIGHT,lw=.65)
            ax.axhline(0,color='#90a4b6',lw=1)
            ax.errorbar(xx,yy,[yy-d.low,d.high-yy],lw=1.8,elinewidth=1,capsize=1.9,color=color,zorder=4)
            ax.scatter(xx-.45,d.F1,s=17,marker='o',linewidth=.6,edgecolor='white',facecolor=color,zorder=5)
            ax.scatter(xx+.45,d.F2,s=17,marker='s',linewidth=.7,edgecolor=color,facecolor='white',zorder=5)
            if not i:
                ax.set_title(labels[j],fontsize=11.3,color=NAVY,loc='left',fontweight='bold',pad=16)
                ax.tick_params(labelbottom=False)
            else:
                ax.set_xlabel('Percentile of '+['change in CAC protection','change in PC1'][j],labelpad=8,color=SLATE)
            if not j:
                ax.set_ylabel(axes[i]+'\nchange (points)',color=color,labelpad=8,fontweight='bold')
            note=f"Pearson r = {d.pearson_r.iloc[0]:.3f}     Spearman ρ = {d.spearman_rho.iloc[0]:.3f}"
            ax.text(.025,.906,note,fontsize=9.3,transform=ax.transAxes,color=SLATE,
                    bbox=dict(boxstyle='square,pad=.15',facecolor='white',edgecolor='none',alpha=.92))
    items=[Line2D([],[],marker=m,lw=0,ms=5.5,mec=NAVY,mfc=f,label=s) for m,f,s in
           [('o',NAVY,'Female batch 1'),('s','white','Female batch 2')]]
    items.append(Line2D([],[],color=NAVY,lw=1.8,label='Mean change'))
    fig.legend(handles=items,loc='lower left',bbox_to_anchor=(.023,.069),ncol=3,frameon=False,
               columnspacing=1.4,handletextpad=.38,labelcolor=NAVY,fontsize=10)
    fig.text(.035,.045,'Each female batch has one pool per genotype. The pilot has two males per genotype. P13 Hi-C has three libraries per genotype.',fontsize=9.4,color=SLATE)
    fig.text(.035,.020,'Groups span 5 percentiles, splitting each end into 1% and 4%. Correlations use individual genomic bins. Share = 5hmCG / (5mCG + 5hmCG).',
             fontsize=9.4,color=SLATE)
    for ext,options in [('png',dict(dpi=180)),('pdf',dict(metadata={'CreationDate':None})),('svg',dict(metadata={'Date':None}))]:
        path=OUT/('profiles.'+ext)
        if path.exists(): raise FileExistsError(path)
        fig.savefig(path,**options)
    plt.close(fig)

if __name__=='__main__':
    print('matplotlib',version('matplotlib'))
    tab=make_data()
    emit(tab,'figure.tsv')
    render(tab)
