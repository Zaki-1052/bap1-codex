# investigations/polycomb/code/plot_zic.py
"""Locus illustration, selected after inspecting the H3K27me3 and RING1B response."""
from plot_joint import *
from matplotlib.ticker import MultipleLocator,MaxNLocator
from matplotlib.patches import FancyArrowPatch,Rectangle

XMIN,XMAX=90.605,92.065
TARGETS=['P7_90698','P7_91130','P7_91957']
ZONES=['90.70','91.13','91.96']
TEAL='#117075';ROSE='#9b355c';COPPER='#bd5425';SKY='#34679a'
def genomic(ax,label,ys=(),bands=True):
    ax.spines[:].set_visible(False)
    ax.set_xlim(XMIN,XMAX)
    ax.set_xticks([])
    ax.set_yticks(ys)
    ax.tick_params(axis='y',length=0,pad=5,labelsize=8.5,labelcolor=QUIET)
    ax.text(-.064,.5,label,transform=ax.transAxes,ha='right',va='center',fontsize=9.6,color=INK)
    if bands:
        p=read(TAB/'zic_regions_p7.tsv').set_index('region')
        for name in TARGETS:
            cur=p.loc[name]
            ax.axvspan(cur.start/1e6,cur.end/1e6,facecolor='#e3edf4',alpha=.78,zorder=-3)
        ax.axvspan(91.4037,91.412,facecolor='#fac995',alpha=.62,zorder=-2)
    return ax

def gene_axis(ax):
    genomic(ax,'Genes',bands=False)
    ax.set_ylim(-1,1)
    source=read(TAB/'zic_region_genes.tsv').set_index('name',verify_integrity=True)
    for name,y in [('Gm28703',-.16),('Zic1',-.17),('Zic4',-.17),('Gm29478',-.17),('Gm31409',-.17)]:
        r=source.loc[name]
        a,b=r.start/1e6,r.end/1e6
        if r.strand=='-':a,b=b,a
        col=INK if name.startswith('Zic') else QUIET
        ax.plot([a,b],[y,y],lw=1.1,color=col)
        ax.plot(b,y,marker='>' if b>a else '<',ms=5.8,color=col)
        if not name.startswith('Zic'):
            ax.text((a+b)/2,.29,name,ha='center',va='center',color=col,fontsize=9.3,fontstyle='italic')
    ax.text(91.345,.29,'Zic1 / Zic4',ha='center',va='center',color=INK,fontsize=9.6,fontweight='bold',fontstyle='italic')
    ax.axvline(91.365,ymin=0,ymax=.33,ls=':',color=QUIET,lw=1)

def profile(ax):
    source=read(TAB/'zic_contact_profiles.tsv.gz')
    x=source[(source.anchor=='Zic_TSS')&source.age.eq('adult')].pivot(index='start',columns='sample',values='oe')
    # Three complete successive 5 kb positions. Missing positions remain gaps.
    y=x.rolling(3,center=True,min_periods=3).mean()
    genomic(ax,'Adult Hi-C\nlog₂(1 + O/E)',[0,2,4,6])
    height=6.2
    for gt,col,txt in [('ctrl',TEAL,'Control'),('mut',ROSE,'Mutant')]:
        subset=y[[c for c in y if c.startswith(gt)]]
        assert subset.shape[1]==3
        z=np.log2(1+subset)
        height=max(height,z.max().max()+.05)
        for c in z:ax.plot((y.index+2500)/1e6,z[c],lw=.55,color=col,alpha=.40)
        ax.plot((y.index+2500)/1e6,z.mean(axis=1),lw=1.25,color=col,label=txt)
    ax.set_ylim(-.04,height)
    ax.legend(ncol=2,loc='upper left',bbox_to_anchor=(.205,1.0),frameon=False,fontsize=9.4,handlelength=1.5)
    ax.text(91.36,4.4,'Promoter\nviewpoint',ha='center',va='center',fontsize=8.5,color=QUIET)
    ax.axvline(91.365,ls=':',color=QUIET,lw=.8,ymin=0,ymax=.47)
    write(y.rename_axis('start').reset_index(),TAB/'zic_profile_display.tsv')

def draw_map():
    fig=plt.figure(figsize=(13.8,10.4))
    fig.text(.033,.977,'Contacts change unevenly across the Zic1–Zic4 locus',weight='bold',color=INK,fontsize=18.5,va='top')
    fig.text(.034,.941,'Mouse cerebellum   |   Independent P7 contact regions in blue   |   New H3K27me3 peaks inside Gm29478 in gold',fontsize=10.7,color=QUIET,va='top')
    left=.165;width=.805
    p=read(TAB/'zic_riegman.tsv').drop_duplicates('PIF_ID')
    a=fig.add_axes([left,.870,width,.047])
    genomic(a,'P7 promoter\ncontacts',bands=False)
    for r in p.itertuples():
        if r.pif_start/1e6>XMAX or r.pif_end/1e6<XMIN:continue
        a.add_patch(Rectangle((r.pif_start/1e6,0), (r.pif_end-r.pif_start)/1e6,.20,facecolor=SKY if r.active else '#94aec9',edgecolor='none'))
    for label,x in zip(ZONES,[90.698,91.130,91.957]):
        a.text(x,.42,label+' Mb',ha='center',va='bottom',weight='bold',fontsize=9.4,color=SKY)
    a.set_ylim(0,1.0)
    gene_axis(fig.add_axes([left,.828,width,.040]))
    profile(fig.add_axes([left,.735,width,.094]))
    d=read(TAB/'zic_profiles.tsv.gz')
    d=d[d.region.eq('tile')].copy()
    y=(d.center.to_numpy())/1e6
    lines=[]
    info=[('ub_d','H2AK119ub'),('ac_d','H3K27ac'),('me3_d','H3K27me3'),('ring_d','RING1B'),('sum_d','Modified CG\nΔ pp')]
    for i,(key,label) in enumerate(info):
        pos=.659-i*.068
        ax=fig.add_axes([left,pos,width,.061])
        if key=='sum_d':
            n=d.ncg.where(d.clean,0).rolling(5,center=True).sum()
            v=(d.sum_d.fillna(0)*d.ncg.where(d.clean,0)).rolling(5,center=True).sum()/n*100
            v=v.where(n>=8)
            ticks=[-20,0,40]
        else:
            v=d[key].where(d.clean)
            ticks=[-2,0,2] if key in ['ac_d','ub_d'] else [0,2,4]
        mask=(y>=XMIN)&(y<=XMAX)
        lines.append(pd.DataFrame(dict(center=d.center,mark=key,display_value=v)))
        genomic(ax,label,ticks)
        lo=min(ticks[0],np.nanmin(v[mask]));hi=max(ticks[-1],np.nanmax(v[mask]))
        ax.set_ylim(lo-.045*(hi-lo),hi+.045*(hi-lo))
        ax.axhline(0,color='#758699',lw=.6)
        for vals,col in [(np.minimum(v,0),TEAL),(np.maximum(v,0),COPPER)]:
            ax.fill_between(y,0,vals,facecolor=col,edgecolor='none',alpha=.70)
            ax.plot(y,vals,color=col,lw=.62)
        ax.axhline(0,color='#758699',lw=.6)
        if i==4:
            ax.set_xticks(np.arange(90.7,92.01,.1))
            ax.tick_params(axis='x',length=3,labelsize=8.7,color=QUIET,pad=3)
    write(pd.concat(lines,ignore_index=True),TAB/'zic_signal_display.tsv.gz')
    fig.text(left,.336,'Chromosome 9 position in Mb (mm10)',fontsize=9.1,color=QUIET)
    fig.text(.970,.336,'Adult change   •   mutant minus control   •   log₂(1 + signal) for histone marks and RING1B',fontsize=9.1,color=QUIET,ha='right')
    # Individual contact-library ratios in each age group.
    ax=fig.add_axes([.110,.115,.352,.150])
    fig.text(.052,.291,'Contact ratio for the outer highlighted regions',weight='bold',fontsize=12.7,color=INK)
    simple(ax)
    raw=read(TAB/'zic_contact_choices.tsv')
    vals=read(TAB/'zic_contact_sides.tsv')
    stat=vals.query("scheme=='ice' and flank==1 and view=='both' and measure=='log_oe' and a=='P7_90698'").iloc[0]
    for j,age in enumerate(['P13','adult']):
        for k,gt in enumerate(['ctrl','mut']):
            xx=j*2.5+k
            z=raw[raw.age.eq(age)&raw['sample'].str.startswith(gt)].preference
            assert len(z)==3
            cc=[TEAL,ROSE][k]
            ax.scatter(xx+np.arange(-1,2)*.09,z,color=cc,s=27,edgecolor='white',lw=.5,zorder=3)
            ax.plot([xx-.21,xx+.21],[z.mean()]*2,color=cc,lw=1.5)
        ax.text(j*2.5+.5,1.05,('P13' if age=='P13' else 'Adult')+'   Δ '+format(stat['early_effect' if j==0 else 'adult_effect'],'+.2f'),transform=ax.get_xaxis_transform(),color=QUIET,ha='center',fontsize=9.5)
    ax.axhline(0,lw=.7,color=QUIET)
    ax.set_xlim(-.5,4.0)
    ax.margins(y=.1)
    ax.set_ylabel('log₂(90.70 / 91.96 Mb)',fontsize=9.5)
    ax.set_xticks([0,1,2.5,3.5],['Control','Mutant']*2,fontsize=9.1)
    # Pointwise contrasts of contact frequency for the eight eligible clusters.
    ax=fig.add_axes([.632,.115,.329,.150])
    fig.text(.542,.291,'Adult contacts from the Zic promoters',weight='bold',fontsize=12.7,color=INK)
    tab=read(TAB/'zic_contact_effects.tsv')
    points=tab.query("age=='adult' and scheme=='ice' and flank==1 and anchor=='Zic_TSS' and estimand=='log_oe'")
    points=points[points.partner.str.startswith('P7_')].sort_values('partner')
    assert len(points)==8
    yy=np.arange(len(points))[::-1]
    ax.axvline(0,color=QUIET,lw=.85)
    for j,(_,r) in zip(yy,points.iterrows()):
        c=SKY if r.partner in TARGETS else INK
        ax.errorbar(r.effect,j,xerr=[[r.effect-r.low],[r.high-r.effect]],fmt='o',color=c,lw=1.3,ms=4,capsize=2)
    ax.set_yticks(yy,[f'{int(k[3:])/1000:.3f}' for k in points.partner],fontsize=8.1)
    ax.set_xlabel('Δ log₂(observed / expected)',fontsize=9.5)
    ax.set_ylabel('Partner (Mb)',fontsize=9.1)
    ax.set_ylim(-.65,7.65);ax.set_xlim(-3.35,.8)
    ax.tick_params(labelsize=8.4)
    fig.text(.038,.041,'Hi-C   Thin lines and points show 3 libraries per genotype and age. Profiles average three 5 kb positions. Bars in the right panel are 95% Welch intervals.',fontsize=9.15,color=QUIET)
    fig.text(.038,.018,'Chromatin   Means of 1 kb log signals. Modified CG is 5mCG + 5hmCG across shared sites in 5 kb windows, in percentage points. Gaps mark excluded bins.',fontsize=9.15,color=QUIET)
    save(fig,'zic_map')
if __name__=='__main__':draw_map()
