# investigations/counts/figures.py
"""Separate genomic reach, sample-level effects and uncertainty in the combined signal."""
from common import *
from graphics import *
from argparse import ArgumentParser
from matplotlib.ticker import PercentFormatter
from matplotlib.patches import Patch

HERE=Path(__file__).resolve().parent
TAB=HERE/'results'
FIG=HERE/'figures'
UPDATED=R/'reviews/final/coordinates'
MARKS=['mc','hmc','modc']
TONES=[MC,HMC,INK]
NAMES=['5mCG','5hmCG','All modified CG']
TAGS=['K119ub_Down','K119ub_Invariant','K119ub_Up']
TITLE=['Loss\n4,941','Below cutoff\n19,085','Gain\n16,471']
GROUP=['#21658c','#65788b','#bb5433']


def data(corrected):
    if corrected:
        t=read(UPDATED/'adult_peaks_effects.tsv.gz').rename(columns={'effect':'delta'})
        d=read(UPDATED/'adult_peaks.tsv.gz',low_memory=False)
        d=d.loc[d.eligible].copy()
        assert len(d)==40497 and d.archived.all() and len(t)==3*len(d)
        assert np.array_equal(d.zero_based_start,d.start-1)
    else:
        t=read(TAB/'peaks_sex_batch_models.tsv.gz').query("method=='edgeR' and mark in @MARKS")
        d=read(TAB/'adult_peaks_records.tsv.gz')
    meta=read(TAB/'adult_samples.tsv')
    all_rows=[]
    for label in TAGS:
        z=d[d.Annotation==label]
        for k,mark in enumerate(MARKS):
            y=t[t.mark==mark].set_index('source_idx').loc[z.source_idx]
            x=z[meta.sample_id+'_'+mark].to_numpy()/z[meta.sample_id+'_total_c'].to_numpy()*100.
            delta=x[:,4:].mean(axis=1)-x[:,:4].mean(axis=1)
            np.testing.assert_allclose(y.delta,delta,atol=1.e-8)
            counts=dict(n=len(z),positive=(delta>1.e-7).sum(),negative=(delta< -1.e-7).sum(),
                       higher=((y.beta>0)&(y.q<.05)).sum(),lower=((y.beta<0)&(y.q<.05)).sum())
            rec=dict(group=label,mark=mark,**counts,median=np.median(delta),mean=delta.mean(),
                    q10=np.quantile(delta,.10),q90=np.quantile(delta,.90))
            effects=x.mean(axis=0)[4:]-x.mean(axis=0)[:4]
            assert np.isclose(effects.mean(),rec['mean'])
            rec.update(dict(zip(['F1','F2','M1','M2'],effects)))
            all_rows.append(rec)
    r=pd.DataFrame(all_rows)
    write(r,(UPDATED if corrected else TAB)/'plot_peaks.tsv',float_format='%.10g')
    print(r.round(3).to_string(index=False))
    return r


def peaks(corrected):
    p=data(corrected)
    fig,axs=plt.subplots(2,2,figsize=(11.8,7.35))
    fig.subplots_adjust(left=.087,right=.987,bottom=.143,top=.824,wspace=.265,hspace=.58)
    fig.text(.02,.967,'Which DNA changes accompany H2AK119ub redistribution?',fontsize=16.8,fontweight='bold')
    info='Adult cerebellum   /   40,497 autosomal peak intervals   /   Four DNA pools per genotype, three mice per pool'
    fig.text(.02,.925,info+('   /   Corrected BED' if corrected else ''),color=SOFT,fontsize=10.6)
    labels=np.arange(3)
    a=axs[0,0]
    panel(a,'A','Any positive change, including small estimates')
    for k,(name,col) in enumerate(zip(MARKS,TONES)):
        y=p[p.mark.eq(name)].set_index('group').loc[TAGS]
        at=labels+.248*(k-1)
        prop=100*y.positive/y.n
        a.bar(at,prop,width=.205,color=col)
        for z,v in zip(at,prop):a.text(z,v+2,f'{v:.0f}%',ha='center',fontsize=8.3)
    a.set_ylim(0,86);a.set_ylabel('Intervals with a positive estimate')
    a.set_xticks(labels,TITLE);a.set_yticks([0,20,40,60,80]);a.yaxis.set_major_formatter(PercentFormatter())
    reference(a)
    a=axs[0,1]
    panel(a,'B','Increases and decreases at q < 0.05')
    for k,(name,col) in enumerate(zip(MARKS,TONES)):
        y=p[p.mark.eq(name)].set_index('group').loc[TAGS]
        at=labels+.248*(k-1)
        a.bar(at,100*y.higher/y.n,width=.205,color=col)
        a.bar(at,-100*y.lower/y.n,width=.205,color=col)
    a.set_ylim(-24,38);a.set_yticks([-20,-10,0,10,20,30],['20%','10%','0','10%','20%','30%'])
    a.set_xticks(labels,TITLE)
    a.axhline(0,linewidth=.9,color=INK);reference(a)
    a.set_ylabel('Decreases   ←     →   Increases')
    a=axs[1,0]
    panel(a,'C','Variation across peaks')
    for k,(name,col) in enumerate(zip(MARKS,TONES)):
        y=p[p.mark.eq(name)].set_index('group').loc[TAGS]
        at=labels+.22*(k-1)
        a.vlines(at,y.q10,y.q90,color=col,linewidth=1.25)
        a.scatter(at,y['median'],s=42,facecolor=col,edgecolor='white',linewidth=.7,zorder=4)
    a.set_ylim(-8.5,12);a.set_xticks(labels,TITLE);a.set_xlabel('H2AK119ub change and number of peaks')
    a.set_ylabel('Median DNA change (points)')
    reference(a);zero(a)
    a.text(.017,.925,'Lines span the 10th–90th percentiles',transform=a.transAxes,fontsize=8.8,color=SOFT)
    a=axs[1,1]
    panel(a,'D','Mean change across peaks in each pair of pools')
    for k,(name,col) in enumerate(zip(MARKS,TONES)):
        y=p[p.mark.eq(name)].set_index('group').loc[TAGS]
        for j,r in enumerate(y.itertuples()):
            groups_with_mean(a,j+.25*(k-1),[r.F1,r.F2,r.M1,r.M2],col,jit=.06,size=29)
    a.set_xlim(-.48,2.48);a.set_xticks(labels,TITLE);a.set_ylim(-1.92,3.85)
    a.set_ylabel('Mutant − control (points)');reference(a);zero(a)
    a.set_xlabel('H2AK119ub change and number of peaks')
    fig.legend(handles=[Patch(facecolor=c,label=nm) for c,nm in zip(TONES,NAMES)],
               loc='center right',bbox_to_anchor=(.986,.885),ncols=3,handlelength=1.1,columnspacing=1.25)
    fig.text(.02,.02,'B uses edgeR with sex and batch. In D each point pairs DNA pools of the same sex and batch. All modified CG includes unresolved calls.',color=SOFT,fontsize=9)
    save(fig,(UPDATED if corrected else FIG)/'peak_changes')


def gene(corrected):
    if corrected:
        x=read(UPDATED/'gene_equivalence.tsv.gz')
        t=x[x.new_joint]
        assert len(t)==5559
        z=read(UPDATED/'equivalence.tsv').query("version=='restored'").rename(columns={'equivalent':'inside'}).sort_values('margin')
    else:
        x=read(TAB/'genes_sex_batch_equivalence.tsv.gz')
        t=x.loc[x.edge_opposed]
        assert len(t)==5560
        z=read(TAB/'equivalence.tsv').query("unit=='genes' and design=='sex_batch' and subset=='opposing_calls'").sort_values('margin')
    fig,ax=plt.subplots(1,2,figsize=(11.2,4.5),gridspec_kw={'width_ratios':[1,1.15]})
    fig.subplots_adjust(left=.075,right=.99,bottom=.205,top=.72,wspace=.33)
    fig.text(.02,.95,'How often does the amount of modified CG stay nearly constant?',fontsize=15.7,fontweight='bold')
    fig.text(.02,.878,f'{len(t):,} adult gene intervals with higher 5mCG and lower 5hmCG by edgeR   /   Four pools per genotype'+('   /   Restored GTF' if corrected else ''),color=SOFT,fontsize=10.4)
    a=ax[0]
    panel(a,'A','Observed change in all modified CG')
    x=t.modc_delta.values
    print('min/max',np.min(x),np.max(x),'missing',np.isnan(x).sum())
    assert np.isfinite(x).all()
    bins=np.arange(-4.25,6.5,.25)
    hist,_=np.histogram(np.clip(x,-4.25,6.125),bins)
    edges=bins.copy();edges[0]=-np.inf;edges[-1]=np.inf
    write(pd.DataFrame(dict(left=edges[:-1],right=edges[1:],n=hist)),(UPDATED if corrected else TAB)/'plot_gene_counts.tsv')
    a.axvspan(-1,1,color='#e4ede6')
    a.bar(bins[:-1],hist,align='edge',width=.23,color=WT)
    a.axvline(0,color=SOFT,lw=.9,ls='--')
    a.set_xlim(-4.3,6.3);a.set_ylabel('Gene intervals');a.set_xlabel('Mutant − control (percentage points)')
    a.set_xticks([-4.125,-2,0,2,4,6.125],['<−4','−2','0','2','4','≥6'])
    a.text(.98,.95,f'{np.sum(np.abs(x)<1):,} estimates\ninside ±1 point',ha='right',va='top',transform=a.transAxes,color=SOFT,fontsize=9)
    a=ax[1]
    panel(a,'B','Evidence for effects inside or outside a margin')
    cats=[('below','Below',WT),('inside','Inside','#488b66'),('above','Above',KO),('unresolved','Unresolved','#dde5eb')]
    assert np.all(z[[u[0] for u in cats]].sum(axis=1)==len(t))
    bottom=np.zeros(len(z),int);y=np.arange(len(z))
    for key,title,col in cats:
        num=z[key].to_numpy()
        a.barh(y,num,left=bottom,height=.57,color=col,label=title)
        for j,(l,n) in enumerate(zip(bottom,num)):
            if n>=440:a.text(l+n*.5,j,f'{n:,}',ha='center',va='center',color=INK if key=='unresolved' else 'white',fontsize=8.4)
        bottom+=num
    a.set_xlim(0,len(t));a.set_yticks(y,['±0.5','±1','±2']);a.invert_yaxis()
    a.set_xlabel('Gene intervals');a.set_ylabel('Margin (percentage points)')
    fig.legend(*a.get_legend_handles_labels(),bbox_to_anchor=(.786,.851),loc='upper center',ncols=4,fontsize=8.7,borderaxespad=0,columnspacing=1.0,handlelength=1.2)
    q=int(z.loc[z.margin.eq(1),'inside'].iat[0])
    a.annotate(f'{q:,} inside',xy=(q/2,1),xytext=(1050,1.39),va='center',fontsize=8.7,color='#295d47',
               arrowprops=dict(arrowstyle='-',lw=.8,color='#295d47',connectionstyle='angle,angleA=0,angleB=90'))
    fig.text(.02,.016,'End bars include tails. B uses moderated pool estimates and a separate 5% false discovery threshold per test over 20,109 intervals.',color=SOFT,fontsize=8.8)
    save(fig,(UPDATED if corrected else FIG)/'equivalence')


if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--corrected',action='store_true',help='Plot directly re-counted GTF and DiffBind spans')
    args=parser.parse_args()
    peaks(args.corrected)
    gene(args.corrected)
